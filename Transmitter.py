import numpy as np
#import matplotlib.pyplot as plt # For the plots that are commented out below
from scipy.signal import resample_poly
from multiprocessing import Process, Event, Queue, parent_process
import traceback
import adi

def generate_matched_filter_tx(samps_per_symbol, n_taps = 101, beta = 0.35):

	# ROOT raised cosine (RRC). The receiver applies the same filter again and RRC * RRC = raised cosine, which is what has zero ISI.
	# A raised cosine at both ends does not have that property.
	t = (np.arange(n_taps) - (n_taps-1)//2) / samps_per_symbol # Time in symbol periods
	h = np.zeros(n_taps)
	for i in range(n_taps):
		if t[i] == 0:
			h[i] = 1 - beta + 4*beta/np.pi
		elif np.isclose(abs(t[i]), 1/(4*beta)): # The general formula is 0/0 here
			h[i] = beta/np.sqrt(2) * ((1+2/np.pi)*np.sin(np.pi/(4*beta)) + (1-2/np.pi)*np.cos(np.pi/(4*beta)))
		else:
			h[i] = (np.sin(np.pi*t[i]*(1-beta)) + 4*beta*t[i]*np.cos(np.pi*t[i]*(1+beta))) / (np.pi*t[i]*(1-(4*beta*t[i])**2))
	return h

def generate_packet(message, samp_rate, samps_per_symbol = 8, baudrate = 9600):

	# Returns the samples of one packet: the sync word and the text. Repeated one after the other they make a signal without jumps

	# Text to be transmitted
	message_bits = ''.join(format(ord(c), '08b') for c in message)
	message_bits = [int(bit) for bit in message_bits]  # Convertir a lista de enteros

	print("Message size is: ", len(message_bits))

	# Sync word
	syncWord_hex = "034776C7272895B0"
	syncWord_bits = ''.join(format(int(syncWord_hex[i:i+2], 16), '08b') for i in range(0, len(syncWord_hex), 2))
	syncWord_bits = [int(bit) for bit in syncWord_bits]

	# Combine both
	bits = syncWord_bits + message_bits
	num_symbols = len(bits)

	print("num symbols is", num_symbols)

	signal = np.array([])

	for bit in bits:
		pulse = np.zeros(samps_per_symbol) #np.ones(samps_per_symbol) * (bit * 2 -1)
		pulse[0] = bit * 2 - 1 # set the first value to either a 1 or -1
		signal = np.concatenate((signal, pulse)) # add the 8 samples to the signal

	#plt.figure(0)
	#plt.plot(signal, '.-')
	#plt.grid(True)
	#plt.show()

	n_taps = 101
	beta = 0.35
	shape_filter_taps = generate_matched_filter_tx(samps_per_symbol, n_taps, beta)

	#plt.figure(1)
	#plt.plot(np.arange(n_taps) - (n_taps-1)//2, shape_filter_taps, '.')
	#plt.grid(True)
	#plt.show()


	# The packet is sent over and over, so shape three packets in a row and (below, after upsampling) keep only the middle one.
	# Its edges then contain the tails of the neighbouring packets and the end joins the start without a jump.
	signal_shaped = np.convolve(np.tile(signal, 3), shape_filter_taps, 'same')

	#plt.figure(2)
	#plt.plot(signal_shaped, '.-')
	#for i in range(num_symbols):
	#    plt.plot([i*samps_per_symbol+n_taps//2,i*samps_per_symbol+n_taps//2], [0, signal_shaped[i*samps_per_symbol+n_taps//2]])
	#plt.grid(True)
	#plt.show()

	upsample_factor = int(samp_rate/(samps_per_symbol*baudrate))

	print("Upsampling by: ", upsample_factor)

	upsampled = resample_poly(signal_shaped, upsample_factor, 1)
	packet_length = len(upsampled)//3

	return upsampled[packet_length:2*packet_length] # The middle packet


class Transmitter(Process):

	# Sends the same packet over and over until stop() is called. The window (Modem.py) creates it, starts it and stops it

	def __init__(self, uri, center_freq, hw_gain, carrier_level):
		Process.__init__(self, daemon=True)
		self.uri = uri
		self.center_freq = center_freq		# [Hz]. Shared with the window, which can change it while it transmits. The same for carrier_level
		self.hw_gain = hw_gain
		self.carrier_level = carrier_level

		self.message = "Hi there! :)"
		self.samp_rate = 1e6
		self.packets_per_buffer = 3		# The Pluto queues several buffers, so the slider takes about 0.2 s to act. Fewer packets act sooner, but a busy PC may leave gaps

		self.tuned_to = 0			# The frequency that the Pluto has now

		self.running = Event()			# Set when it is on air
		self.errors = Queue()			# What went wrong, to show it in the window
		self.stop_request = Event()

	def setup(self):
		sdr = adi.Pluto(self.uri)
		sdr.sample_rate = int(self.samp_rate)
		sdr.tx_rf_bandwidth = int(self.samp_rate) # filter cutoff, just set it to the same as sample rate
		self.tune(sdr)
		sdr.tx_hardwaregain_chan0 = self.hw_gain # Increase to increase tx power, valid range is -90 to 0 dB
		sdr.tx_cyclic_buffer = False # A cyclic buffer cannot be changed while it plays, so transmit() feeds the Pluto all the time instead

		return sdr

	def tune(self, sdr):

		frequency = int(self.center_freq.value)
		if(frequency != self.tuned_to): # Only when it changes, because every time the signal is cut for a moment
			sdr.tx_lo = frequency
			self.tuned_to = frequency

	def transmit(self):

		packet = generate_packet(self.message, self.samp_rate)
		data = np.tile(packet, self.packets_per_buffer)
		scale = 0.8 * 2**15 / np.max(np.abs(packet)) # From the peak: sdr.tx() casts to int16 and wraps around without any warning if it overflows

		sdr = self.setup()
		window = parent_process()
		level = self.carrier_level.value

		try:
			sdr.tx(scale * (data + 1j*level))
			self.running.set()

			while(not self.stop_request.is_set() and window.is_alive()): # If the window crashes, do not stay on air
				self.tune(sdr)
				previous_level, level = level, self.carrier_level.value
				carrier = np.linspace(previous_level, level, len(data)) # Glides to the new level, so moving the slider puts no steps in the signal
				sdr.tx(scale * (data + 1j*carrier)) # Waits for room in the Pluto's queue, and that sets the pace of this loop

		finally: # Also after Ctrl+C
			sdr.tx_destroy_buffer()
			sdr.tx_hardwaregain_chan0 = -89.75 # The minimum, so it stays quiet until the next start

	def run(self):

		try:
			self.transmit()
		except Exception as error:
			traceback.print_exc()
			self.errors.put(str(error))

	def stop(self): # Called by the window

		self.stop_request.set()
		self.join(1)
		if(self.is_alive()): # Still trying to connect, or the Pluto does not answer any more
			self.terminate()
