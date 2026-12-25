# Wrote by Gabriel Otero Pérez
# 2025

import numpy as np
import adi
from multiprocessing import Process, Event, Queue, parent_process
from threading import Thread
import os
import traceback
from scipy.signal import firwin, lfilter

def end_with_the_window():

	# Each process calls this when it starts. If the window crashes they end too, instead of waiting for samples forever
	def wait():
		parent_process().join()
		os._exit(1)

	Thread(target=wait, daemon=True).start()


class Demod(Process):

	def __init__(self, samples_buffer, matched_filter, downsample_factor, sps, processing_block_size, iq_output_buffer, bits_buffer, eye_output_buffer, packet_found):
		Process.__init__(self, daemon=True)
		self.samples_buffer = samples_buffer
		self.matched_filter = matched_filter
		self.downsample_factor = downsample_factor
		self.sps = sps
		self.block_size = processing_block_size
		self.iq_output_buffer = iq_output_buffer
		self.bits_buffer = bits_buffer
		self.eye_output_buffer = eye_output_buffer
		self.packet_found = packet_found

		## Filter memories
		# The stream arrives in blocks. Each filter has to continue where it stopped in the previous block, otherwise it starts from zeros and spoils the symbols next to every block edge
		self.decimation_filter = firwin(20*self.downsample_factor + 1, 1/self.downsample_factor, window=('kaiser', 5.0)) # Same low pass that resample_poly uses
		self.decimation_state = np.zeros(len(self.decimation_filter)-1, dtype=complex)
		self.decimation_start = 0	# First sample to keep in the next block
		self.matched_state = np.zeros(len(self.matched_filter)-1, dtype=complex)

		## Mueller and Muller parameters
		# To be saved between iterations
		self.mu = 0.0						# Guess of the timing phase offset/error
		self.mu_gain = 0.175					# Proportional part K_p of the PLL
		self.omega = self.sps					# Estimate of the number of samples per symbol
		self.omega_gain = 0.25 * self.mu_gain * self.mu_gain	# Gain setting for the integrator constant K_i (see phased locked loops)
		self.omega_relative_limit = 0.005			# Sets the maximum relative deviation from Omega and depends on the clock specifications, i.e., ppm
		self.omega_mid = self.omega
		self.omega_limit = self.omega_mid * self.omega_relative_limit

		self.orphan_samples = 0				# Number of samples pending to merge with the next block
		self.interpolation_factor = 1				# Not used for now

		# Initialized but need to be restarted
		self.ii = 0 # Input index
		self.oo = 2 # Output index
		self.orphans = np.zeros(0, dtype=complex)

		# Auxiliary vectors to save the inputs that we need in each iteration as well as the decisions we make. MM_Sync makes them as long as each block and only keeps the last 2 values of the previous one
		self.inputs = np.zeros(2, dtype=complex)		# Grabbed samples
		self.decisions = np.zeros(2, dtype=complex)	# Sliced symbols


		## AGC parameters
		self.agc_gain = 0.005
		self.e_gain = 1.0
		self.min_e_gain = -20.0
		self.max_e_gain = 20.0
		#2
		self.agc_alpha = 0.0005	# Average over ~150 symbols. With 0.01 it was ~8 symbols, so the gain followed the data itself
		self.avg_power = 0
		self.reference = 1.0


		## Costas Loop parameters
		#To be saved between iterations
		self.costas_alpha = 0.132
		self.costas_beta = 0.00932
		self.costas_phase_offset = 0.0
		self.costas_freq_offset = 0.0
		self.costas_freq_limit = 1.0	# [rad/symbol], about 1.5 kHz, like GNU Radio. Without it the estimate drifts away while nobody transmits, and may not find the signal when it comes
		self.blocks_without_packets = 0

	def branchless_clip(self, x, clip):
		return 0.5 * (abs(x + clip) - abs(x - clip))

	def RMS_AGC(self, samples):

		output = np.zeros_like(samples)
		for i in range(len(samples)):
			sample = samples[i]*self.e_gain
			#sample = np.clip(sample, -1e10, 1e10)
			self.e_gain += (1-np.abs(sample))*self.agc_gain
			#self.e_gain = max(self.min_e_gain, min(self.e_gain, self.max_e_gain))
			output[i] = sample

		return output

	def RMS_AGC2(self, samples):

		output = np.zeros_like(samples)

		if(self.avg_power == 0): # First block: start from its power instead of from 0
			self.avg_power = np.mean(np.abs(samples)**2)

		for i in range(len(samples)):

			self.avg_power = (1-self.agc_alpha)*self.avg_power + self.agc_alpha*(np.abs(samples[i])**2)
			rms = np.sqrt(self.avg_power) + 1e-12 # Never divide by 0
			output[i] = (samples[i]/rms)*self.reference

		return output

	def MM_Sync(self, samples):

		# GNU Radio implementation of M&M: https://edfuentetaja.github.io/sdr/m_m_gnu_radio_analysis/

		samples = np.concatenate((self.orphans, samples))

		#print(f"Processing {len(samples)} samples...")

		# Reset the auxiliary vectors
		self.inputs = np.concatenate((self.inputs[self.oo-2:self.oo], np.zeros(len(samples), dtype=complex)))
		self.decisions = np.concatenate((self.decisions[self.oo-2:self.oo], np.zeros(len(samples), dtype=complex)))
		instants = np.zeros(len(self.inputs))	# Where each symbol was sampled [samples], for the eye diagram

		# Reset the output index. First 2 samples come from the previous block
		self.oo = 2

		num_inputs = len(samples) - self.sps # If TX transmits 9600 symbols/s and we sample at (1e6/downsample) = (1e6/8) = (125e3), then we have (125e3/9600) ~ 13 samples per symbol (self.sps). Therefore, process samples until I don't have enough for another symbol, i.e., to "jump" to the next symbol.

		while(self.ii < num_inputs and self.oo < len(self.inputs)):
			# New input to the synchronizer
			# mu is the fraction of a sample between ii and ii+1, so interpolate between those two (int(mu) is always 0, i.e., the timing was rounded down to a whole sample)
			self.inputs[self.oo] = samples[self.ii] + self.mu * (samples[self.ii + 1] - samples[self.ii])
			instants[self.oo] = self.ii + self.mu

			# Slicer. +1/-1 like the symbols: with 1/0 the error below is not 0 even when the timing is perfect
			self.decisions[self.oo] = (1 if np.real(self.inputs[self.oo]) > 0 else -1) + 1j * (1 if np.imag(self.inputs[self.oo]) > 0 else -1)

			# Compute the error
			y = (self.inputs[self.oo] - self.inputs[self.oo-2]) * np.conj(self.decisions[self.oo-1])
			x = (self.decisions[self.oo] - self.decisions[self.oo-2]) * np.conj(self.inputs[self.oo-1])
			timing_error = self.branchless_clip(np.real(y-x), 1.0) # Clipped, like GNU Radio does: while the AGC settles the samples can be huge and would throw the loop far away

			# Update M&M variables
			self.omega = self.omega + self.omega_gain * timing_error
			self.omega = self.omega_mid + self.branchless_clip(self.omega-self.omega_mid, self.omega_limit)
			self.mu = self.mu + self.omega + self.mu_gain * timing_error
			#print(f"Omega is {self.omega}")

			self.ii += int(np.floor(self.mu))
			self.mu = self.mu - np.floor(self.mu)

			# Saw this clamp in satdump's implementation
			if (self.ii < 0):
				self.ii = 0

			self.oo += 1

			#print(f"mu is: {self.mu}. Omega is: {self.omega}")

		#print(f"Termino y mu es {self.mu}")
		# Check whether we need orphan samples for the next block
		if(self.ii >= len(samples)): # We don't need the remaining samples and we need to jump some of the new
			self.ii = self.ii - len(samples)
			self.orphans = np.zeros(0, dtype=complex)

		else:	# We do need the orphan samples so that we don't lose continuity
			self.orphans = samples[self.ii:]
			self.ii = 0


		#print(f"mu is: {self.mu}. Omega is: {self.omega}")
		# Return the output, plus the samples it was taken from and where (for the eye diagram)
		return self.inputs[2:self.oo], samples, instants[2:self.oo] # self.oo is updated but not included


	def Costas_Loop(self, samples):

		num_samples = len(samples)
		output = np.zeros(num_samples, dtype=complex)
		phases = np.zeros(num_samples)

		for i in range(num_samples):

			# Correct the input sample according to the estimated phase offset
			phases[i] = self.costas_phase_offset
			output[i] = samples[i] * np.exp(-1j*self.costas_phase_offset)

			# Compute the new error estimate
			error = self.branchless_clip(self.error_detector(output[i]), 1.0) # Clipped for the same reason as in MM_Sync

			# Update the loop
			self.costas_freq_offset = self.branchless_clip(self.costas_freq_offset + self.costas_beta * error, self.costas_freq_limit)
			self.costas_phase_offset += self.costas_freq_offset + (self.costas_alpha * error)

			while self.costas_phase_offset >= 2*np.pi:
				self.costas_phase_offset -= 2*np.pi
			while self.costas_phase_offset < 0:
				self.costas_phase_offset += 2*np.pi

		return output, phases


		#TODO: output frequency offset evolution to a buffer for plotting.


	def restart_if_lost(self):

		# The Costas loop can hold on to a wrong frequency, above all with a strong residual carrier. Then the signal is there but no packet arrives.
		# After a second like that, search again from the frequency the Pluto is tuned to
		self.blocks_without_packets += 1

		if(self.packet_found.is_set()):
			self.packet_found.clear()
			self.blocks_without_packets = 0

		if(self.blocks_without_packets*self.block_size >= 1e6): # 1 s at 1 MS/s
			self.costas_freq_offset = 0.0
			self.blocks_without_packets = 0

	def error_detector(self, sample): #BPSK

		err = np.real(sample) * np.imag(sample)
		return err

	def slicer(self, complex_samples): # Only BPSK for now.

		# If BPSK...
		real_parts = np.real(complex_samples)
		bits = np.where(real_parts >= 0, 1, 0)
		# else...

		return bits

	def decimate(self, samples):

		filtered, self.decimation_state = lfilter(self.decimation_filter, 1, samples, zi=self.decimation_state)
		output = filtered[self.decimation_start::self.downsample_factor]
		self.decimation_start = (self.decimation_start - len(samples)) % self.downsample_factor # Only changes if the block is not a multiple of the decimation

		return output

	def eye_traces(self, samples, instants, phases):

		# Cut the filtered waveform from one symbol before to one symbol after each decision, with its carrier phase removed.
		# An eye has to come from these samples: the symbols alone (1 sample per symbol) say nothing about what happens between decisions.
		offsets = np.arange(-self.sps, self.sps + 1)
		complete = (instants >= self.sps) & (instants < len(samples) - self.sps - 1) # Skip the ones cut by the block edges
		traces = np.interp(instants[complete, None] + offsets, np.arange(len(samples)), samples)

		return np.real(traces * np.exp(-1j*phases[complete, None]))


	def run(self):

		end_with_the_window()

		while(1):

			iq_data = self.samples_buffer.get() # Gets a block of size "FFT size"

			# Coarse Frequency Sync (i.e., Doppler) TODO

			# Decimate
			iq_data_dec = self.decimate(iq_data)
			# Sample rate here should be 1 MHz/8 = 125 KHz and we should have ~13 samples per symbol (self.sps)

			# Apply matched filter
			iq_data_filtered, self.matched_state = lfilter(self.matched_filter, 1, iq_data_dec, zi=self.matched_state)

			# AGC
			data_controlled_gain = self.RMS_AGC2(iq_data_filtered)

			# Clock Sync (Mueller and Muller)
			data_time_synced, waveform, instants = self.MM_Sync(data_controlled_gain)

			# Fine Frequency Sync (Costas Loop)
			data_freq_synced, phases = self.Costas_Loop(data_time_synced)

			# Output of demod
			self.iq_output_buffer.put(data_freq_synced)
			self.bits_buffer.put(self.slicer(data_freq_synced))
			if(not self.eye_output_buffer.full()): # The window cannot draw all the blocks. Skip some, or they would pile up and the eye would fall behind the signal
				self.eye_output_buffer.put(self.eye_traces(waveform, instants, phases))

			self.restart_if_lost()

class BitStreamProcessing(Process):

	def __init__(self, bitstream_buffer, syncWord, text_output_buffer, packet_found):
		Process.__init__(self, daemon=True)

		self.bitstream = bitstream_buffer
		self.text_output_buffer = text_output_buffer
		self.packet_found = packet_found # Tells Demod that it is receiving well
		self.syncWord = int(syncWord, 16)
		self.syncLength = 64
		self.syncWordInverted = ~self.syncWord & ((1 << self.syncLength) - 1) # 0xFCB88938D8D76A4F
		self.buffer_size = self.syncLength
		self.data_register = 0

		self.state = "SEARCHING_SYNC"
		self.flip_bits = 0 # To remove abiguity
		self.bit_counter = 0

		self.frame_size = 96 # [bits]
		self.frame_buffer = []

		self.state_switch = {
			'SEARCHING_SYNC' : self.searching_sync,
			'GATHERING_TM_TRANSFER_FRAME' : self.gathering_TM_Transfer_frame
		}



	def searching_sync(self):

		if(self.data_register == self.syncWord):
			print("Sync detected!")
			self.packet_found.set()
			self.state = 'GATHERING_TM_TRANSFER_FRAME'
		elif(self.data_register == self.syncWordInverted):
			print("Inverted Sync detected! Flipping bits...")
			self.packet_found.set()
			self.state = 'GATHERING_TM_TRANSFER_FRAME'
			self.flip_bits ^=1 # Invert bits if an inverted sync was received.

	def gathering_TM_Transfer_frame(self):

		self.bit_counter += 1

		self.frame_buffer.append(self.data_register & 0x1)

		if(self.bit_counter == self.frame_size): # TODO: send raw frame to another process/machine for further decoding.

			chars = []
			for b in range(0, len(self.frame_buffer), 8):  # Process bytes
				byte = self.frame_buffer[b:b+8]
				byte_str = ''.join(str(bit) for bit in byte)
				chars.append(chr(int(byte_str, 2)))
			text = ''.join(chars)
			self.text_output_buffer.put(text)
			try:
				print("The received text is: ", text)
			except UnicodeEncodeError: # A packet with errors can have characters that some terminals cannot print
				print("The received text is: ", ascii(text))

			self.state = 'SEARCHING_SYNC'
			self.bit_counter = 0
			self.frame_buffer = []

	def run(self):

		end_with_the_window()

		while(1):

			new_bits = self.bitstream.get() # Will block if buffer is empty

			for bit in new_bits:

				bit = int(bit) ^ self.flip_bits #  flip_bits will tell whether we flip the bits or not for reception.
				# DBPSK
				#received_bit = int(bit) ^ self.last_bit
				#self.last_bit = received_bit


				# Store a new bit
				self.data_register = ((self.data_register << 1) | (int(bit) & 0x1)) & ((1 << self.buffer_size) - 1)

				# Process the new data
				self.state_switch[self.state]()



class PlutoSDR(Process):

	def __init__(self, uri, sample_rate, center_freq, num_samps, hw_gain, buff, buffer_fft, running, errors):
		Process.__init__(self, daemon=True)
		self.uri = uri
		self.sample_rate = sample_rate
		self.center_freq = center_freq # [Hz]. Shared with the window, which can change it while it receives
		self.tuned_to = 0 # The frequency that the Pluto has now
		self.num_samps = num_samps # number of samples we need per FFT
		self.hw_gain = hw_gain
		self.buff = buff
		self.buffer_fft = buffer_fft
		self.running = running
		self.errors = errors

	def setup(self):
		sdr = adi.Pluto(self.uri)
		sdr.gain_control_mode_chan0 = 'manual'
		sdr.rx_hardwaregain_chan0 = self.hw_gain # dB
		self.tune(sdr)
		sdr.sample_rate = int(self.sample_rate)
		sdr.rx_rf_bandwidth = int(self.sample_rate) # filter width, just set it to the same as sample rate for now
		sdr.rx_buffer_size = 32768 #self.num_samps # number of samples returned per call to rx()

		return sdr

	def tune(self, sdr):

		frequency = int(self.center_freq.value)
		if(frequency != self.tuned_to): # Only when it changes, because every time the signal is cut for a moment
			sdr.rx_lo = frequency
			self.tuned_to = frequency

	def receive(self):

		sdr = self.setup()
		buffer_samples = np.array([], dtype=np.complex64)

		sdr.rx() # The first block only tells that the samples are arriving
		self.running.set()

		while(1):

			self.tune(sdr)

			# Receive a new block of samples (32768)
			samples = sdr.rx()

			# Fill in the buffer
			buffer_samples = np.concatenate((buffer_samples, samples))


			while len(buffer_samples) >= self.num_samps:
				block = buffer_samples[:self.num_samps]
				self.buff.put(block)
				self.buffer_fft.put(block)
				buffer_samples = buffer_samples[self.num_samps:]
				#print("Buffer has ", self.buff.qsize(), "blocks")
				#print("Buffer fft has ", self.buffer_fft.qsize(), "blocks")

	def run(self):

		end_with_the_window()

		try:
			self.receive()
		except Exception as error:
			traceback.print_exc()
			self.errors.put(str(error))

class FFT_Process(Process):

	def __init__(self, fft_size, num_avg, sample_rate, buff, output_buffer):
		Process.__init__(self, daemon=True)
		self.fft_size = fft_size
		self.sample_rate = sample_rate
		self.numAvg = num_avg
		self.buff = buff
		self.output_buffer = output_buffer

	def run(self):

		end_with_the_window()

		PSD_shifted = np.zeros(self.fft_size, dtype=np.float64)
		fft_count = 0
		while(1):
			samples = self.buff.get() # Will block if buffer is empty. Gets fft_size samples.
			samples = samples*np.hamming(self.fft_size) # Apply a Hamming window
			PSD = np.abs(np.fft.fft(samples))**2 / (self.fft_size*self.sample_rate)
			PSD_log = 10.0*np.log10(PSD + 1e-12) # Never log10(0): the samples are 0 for a moment while the Pluto gets its settings
			PSD_shifted += np.fft.fftshift(PSD_log)
			fft_count += 1

			if(fft_count == self.numAvg):
				self.output_buffer.put(PSD_shifted/self.numAvg)
				PSD_shifted = np.zeros_like(PSD_shifted)
				fft_count = 0

			#print("We have ", self.output_buffer.qsize(), " FFTs")



def generate_matched_filter(samps_per_symbol, n_taps = 101, beta = 0.35):

	# Same ROOT raised cosine (RRC) as the transmitter, see the comment there
	t = (np.arange(n_taps) - (n_taps-1)//2) / samps_per_symbol # Time in symbol periods
	h = np.zeros(n_taps)
	for i in range(n_taps):
		if t[i] == 0:
			h[i] = 1 - beta + 4*beta/np.pi
		elif np.isclose(abs(t[i]), 1/(4*beta)): # The general formula is 0/0 here
			h[i] = beta/np.sqrt(2) * ((1+2/np.pi)*np.sin(np.pi/(4*beta)) + (1-2/np.pi)*np.cos(np.pi/(4*beta)))
		else:
			h[i] = (np.sin(np.pi*t[i]*(1-beta)) + 4*beta*t[i]*np.cos(np.pi*t[i]*(1+beta))) / (np.pi*t[i]*(1-(4*beta*t[i])**2))

	return h/samps_per_symbol


class Receiver:

	# The four processes of the receiver and the queues that join them: samples -> symbols -> bits -> text, and samples -> spectrum.
	# The window (Modem.py) creates it, starts it, stops it, and draws what comes out of the *_output_buffer queues

	samp_rate = 1e6
	fftSize = 4096
	num_avg_ffts = 20.0 # For visualization purposes.
	target_samples_per_symbol = 13
	baudrate = 9600
	beta = 0.35 # Of the root raised cosine, the same as in the transmitter
	bandwidth = baudrate*(1 + beta) # [Hz]. What the signal takes up, and what the matched filter lets through

	def __init__(self, uri, center_freq, hw_gain):

		# BPSK parameters
		downsample = int(self.samp_rate/(self.baudrate*self.target_samples_per_symbol))
		print("Downsample is now: ", str(downsample))
		mtchd_filter = generate_matched_filter(samps_per_symbol = self.target_samples_per_symbol, n_taps = 12*self.target_samples_per_symbol + 1, beta = self.beta) # 12 symbols long, like the one in the transmitter (101 taps at 8 samples per symbol)
		syncWord_hex = "034776C7272895B0"

		sampling_buffer = Queue()
		sampling_buffer_fft = Queue()
		binary_buffer = Queue()
		packet_found = Event()
		self.fft_output_buffer = Queue()
		self.mm_iq_output_buffer = Queue()
		self.eye_output_buffer = Queue(maxsize=1) # Demod only fills it again when the window has taken the last block
		self.text_output_buffer = Queue()

		self.running = Event()	# Set when samples arrive
		self.errors = Queue()	# What went wrong, to show it in the window

		self.processes = [
			PlutoSDR(uri = uri, sample_rate = self.samp_rate, center_freq = center_freq, num_samps = self.fftSize, hw_gain = hw_gain, buff = sampling_buffer, buffer_fft = sampling_buffer_fft, running = self.running, errors = self.errors),
			FFT_Process(fft_size = self.fftSize, num_avg = self.num_avg_ffts, sample_rate = self.samp_rate, buff = sampling_buffer_fft, output_buffer = self.fft_output_buffer),
			Demod(samples_buffer = sampling_buffer, matched_filter = mtchd_filter, downsample_factor = downsample, sps = self.target_samples_per_symbol, processing_block_size = self.fftSize, iq_output_buffer = self.mm_iq_output_buffer, bits_buffer = binary_buffer, eye_output_buffer = self.eye_output_buffer, packet_found = packet_found),
			BitStreamProcessing(bitstream_buffer = binary_buffer, syncWord = syncWord_hex, text_output_buffer = self.text_output_buffer, packet_found = packet_found)
		]

	def start(self):
		for process in self.processes:
			process.start()

	def is_alive(self):
		return all(process.is_alive() for process in self.processes)

	def stop(self):
		for process in self.processes:
			process.terminate()
