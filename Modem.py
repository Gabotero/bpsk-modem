# The modem: one window that controls one Pluto, to transmit and to receive at the same time

import numpy as np
from multiprocessing import Value, set_start_method
from collections import deque
import dearpygui.dearpygui as dpg
import time

from Transmitter import Transmitter
from Receiver import Receiver
from FrequencyDisplay import FrequencyDisplay

TX_COLOR = (231, 102, 36)
RX_COLOR = (74, 156, 245)

class Section:

	# What both sections have: the frequency, the settings of the Pluto, a button to start and stop, and a line that says how it is going.
	# start_radio() is different in each one. It returns a Transmitter or a Receiver, already started

	def __init__(self, title, color, action, gain, min_gain, max_gain):

		self.action = action
		self.radio = None # The Transmitter or the Receiver, while it is running
		self.waiting = False # The button was pressed, but the other section is still connecting
		self.center_frequency = Value('d', 0) # [Hz]. The Transmitter or the Receiver follows it while it is running

		dpg.add_text(title, color=color)
		self.display = FrequencyDisplay(145000000, color)
		self.address = dpg.add_input_text(label="Pluto address", default_value="ip:192.168.2.1", width=170) # The same in both sections: one Pluto does both. They could also use two
		self.gain = dpg.add_input_double(label="Gain [dB]", default_value=gain, min_value=min_gain, max_value=max_gain, min_clamped=True, max_clamped=True, step=0, format="%.2f", width=170)

	def add_button(self):

		self.button = dpg.add_button(label="Start " + self.action, width=-1, height=35, callback=self.button_pressed)
		self.status = dpg.add_text("Stopped", wrap=300)

	def button_pressed(self):

		if(self.radio is None and not self.waiting):
			self.start()
		else:
			self.stop()

	def start(self):

		self.uri = dpg.get_value(self.address).strip()
		if(":" not in self.uri):
			self.uri = "ip:" + self.uri
		self.waiting = True # update() starts the radio

		self.allow_changes(False)
		dpg.set_item_label(self.button, "Stop " + self.action)
		self.show("Connecting to %s..."%self.uri)

	def stop(self):

		if(self.radio is not None):
			self.radio.stop()
			self.radio = None

		self.waiting = False

		self.allow_changes(True)
		dpg.set_item_label(self.button, "Start " + self.action)
		self.show("Stopped")

	def is_running(self):

		return self.radio is not None and self.radio.running.is_set()

	def is_connecting(self):

		return self.radio is not None and not self.radio.running.is_set()

	def update(self): # Called for every frame

		self.display.update()

		# One at a time: a Pluto that gets the settings of both sections at once can stay paused, sending and receiving only zeros
		if(not self.other.is_connecting()):

			self.center_frequency.value = self.display.frequency

			if(self.waiting):
				self.waiting = False
				self.radio = self.start_radio(self.uri, dpg.get_value(self.gain))

		if(self.radio is None):
			return

		if(not self.radio.is_alive()): # Something failed
			error = "stopped by itself, see the terminal" if self.radio.errors.empty() else self.radio.errors.get()
			self.stop()
			self.show("Error with %s: %s"%(self.uri, error), (255, 100, 100))
		elif(self.is_running()):
			self.show(self.action.capitalize())

	def allow_changes(self, allow): # The Pluto only gets these settings when it starts. The frequency can change at any time

		for setting in (self.address, self.gain):
			dpg.configure_item(setting, enabled=allow)

	def show(self, text, color = (255, 255, 255)):

		dpg.configure_item(self.status, default_value=text, color=color)


class TransmitterSection(Section):

	def __init__(self):

		Section.__init__(self, "TRANSMITTER", TX_COLOR, "transmitting", gain=0, min_gain=-89.75, max_gain=0)

		self.carrier_level = Value('d', 0.2) # Residual carrier, 90 degrees away from the data, to see how visible it is. At 1 it is as strong as the symbols
		dpg.add_text("Residual carrier (1 = same as the symbols)")
		dpg.add_slider_float(default_value=self.carrier_level.value, min_value=0, max_value=1, clamped=True, format="%.2f", width=-1, callback=self.slider_moved)

		self.add_button()

	def slider_moved(self, sender, value):

		self.carrier_level.value = value

	def start_radio(self, uri, gain):

		transmitter = Transmitter(uri, self.center_frequency, gain, self.carrier_level)
		transmitter.start()

		return transmitter


class Band:

	# The part of the spectrum that a section uses: a line in its centre, the bandwidth around it, and a label with the frequency.
	# They are dim while the section is stopped. When the band is out of sight, the label stays at the edge of the plot

	def __init__(self, name, color, label_level, top, bottom): # The color fades from the top of the plot to the bottom: opacity from 0 to 255

		self.name = name
		self.color = color
		self.label_level = label_level # [dB]
		self.top = top
		self.bottom = bottom
		self.area = dpg.draw_rectangle((0, 0), (0, 0), multicolor=True, thickness=0)
		self.label = dpg.add_plot_annotation(clamped=True)

		# The line is a series, created before the one of the signal, so it stays behind. In front it would hide the residual carrier
		self.line = dpg.add_vline_series([], parent="fft_plot_y_axis")
		with dpg.theme() as line_theme:
			with dpg.theme_component(dpg.mvVLineSeries):
				self.line_color = dpg.add_theme_color(dpg.mvPlotCol_Line, category=dpg.mvThemeCat_Plots)
				dpg.add_theme_style(dpg.mvPlotStyleVar_LineWeight, 2, category=dpg.mvThemeCat_Plots)
		dpg.bind_item_theme(self.line, line_theme)

	def update(self, frequency, running, start, end): # The plot goes from start to end. Everything in MHz

		half = Receiver.bandwidth/2e6
		opacity = 1 if running else 0.3
		top = self.color + (int(self.top*opacity),)
		bottom = self.color + (int(self.bottom*opacity),)
		text = "%s  %.6f MHz"%(self.name, frequency)
		if(frequency < start):
			text = "<  " + text
		if(frequency > end):
			text = text + "  >"

		dpg.configure_item(self.area, pmin=(frequency - half, -50), pmax=(frequency + half, 50), color=self.color + (int(120*opacity),), color_upper_left=top, color_upper_right=top, color_bottom_left=bottom, color_bottom_right=bottom)
		dpg.set_value(self.line, [[frequency]])
		dpg.set_value(self.line_color, self.color + (int(255*opacity),))
		dpg.configure_item(self.label, label=text, default_value=(frequency, self.label_level), color=self.color if running else (90, 90, 95))


class ReceiverSection(Section):

	def __init__(self):

		Section.__init__(self, "RECEIVER", RX_COLOR, "receiving", gain=60, min_gain=0, max_gain=73)

		self.constellation_plot_queue = deque(maxlen=2048)
		self.eye_plot_queue = deque(maxlen=500)
		sps = Receiver.target_samples_per_symbol
		self.eye_xAxis = np.append(np.arange(-sps, sps + 1)/sps, np.nan) # The NaN lifts the pen between traces
		self.num_packets = 0

		self.add_button()
		self.received_text = dpg.add_text("", wrap=300)

	def add_plots(self):

		dpg.add_text("Sample rate is: %.2f [MS/s]. Averaging %d FFTs. Bandwidth of the signal: %.1f [kHz]"%(Receiver.samp_rate/1e6, Receiver.num_avg_ffts, Receiver.bandwidth/1e3), tag = "performance_info")
		dpg.add_text("Fps: 000.00f", tag="fps_tag")

		with dpg.theme() as scatter_theme:
			with dpg.theme_component(dpg.mvScatterSeries):
				dpg.add_theme_color(dpg.mvPlotCol_Line, (255, 0, 0), category=dpg.mvThemeCat_Plots)
				#dpg.add_theme_style(dpg.mvPlotStyleVar_Marker, dpg.mvPlotMarker_Square, category=dpg.mvThemeCat_Plots)
				dpg.add_theme_style(dpg.mvPlotStyleVar_MarkerSize, 2, category=dpg.mvThemeCat_Plots)

		with dpg.theme() as spectrum_theme:
			with dpg.theme_component(dpg.mvLineSeries):
				dpg.add_theme_color(dpg.mvPlotCol_Line, (170, 205, 250), category=dpg.mvThemeCat_Plots)

		with dpg.plot(label = "Spectrum", width = -1, height = 400):
			dpg.add_plot_legend()
			dpg.add_plot_axis(dpg.mvXAxis, label = "Frequency [MHz]", tag = "fft_plot_x_axis")

			dpg.add_plot_axis(dpg.mvYAxis, label = "PSD", tag = "fft_plot_y_axis")
			dpg.set_axis_limits(dpg.last_item(), -50, 50)

			self.tx_band = Band("TX", TX_COLOR, label_level = 45, top = 110, bottom = 0)
			self.rx_band = Band("RX", RX_COLOR, label_level = 37, top = 0, bottom = 110)

			dpg.add_line_series([], [], parent="fft_plot_y_axis", tag = "fft_plot")
			dpg.bind_item_theme("fft_plot", spectrum_theme)

		with dpg.group(horizontal=True):

			with dpg.plot(label = "Constellation diagram", width = 430, height = -1):
				dpg.add_plot_axis(dpg.mvXAxis, label = "In-Phase (I)")
				dpg.set_axis_limits(dpg.last_item(), -2, 2)
				dpg.add_plot_axis(dpg.mvYAxis, label = "Quadrature (Q)", tag = "iq_constellation_y_axis")
				dpg.set_axis_limits(dpg.last_item(), -2, 2)

				scatter = dpg.add_scatter_series([], [], label="IQ data", parent="iq_constellation_y_axis", tag="iq_plot")

			with dpg.plot(label = "Eye diagram", width = -1, height = -1):
				dpg.add_plot_axis(dpg.mvXAxis, label = "Time from the decision instant [symbols]")
				dpg.set_axis_limits(dpg.last_item(), -1, 1)
				dpg.add_plot_axis(dpg.mvYAxis, label="Amplitude", tag="eye_diagram_y_axis")
				dpg.set_axis_limits(dpg.last_item(), -2, 2)
				dpg.add_line_series([], [], parent="eye_diagram_y_axis", tag="eye_plot")

		dpg.bind_item_theme(scatter, scatter_theme)

	def show_bands(self): # In the spectrum, which is always centred on the receiver

		tx = self.other.display.frequency
		rx = self.display.frequency

		# Zoom out until the transmitter is in sight too, unless it is so far that the receiver cannot hear it
		reach = Receiver.samp_rate/16
		needed = abs(tx - rx) + Receiver.bandwidth/2
		while(reach < needed < Receiver.samp_rate/2):
			reach *= 2

		start = (rx - reach)/1e6
		end = (rx + reach)/1e6
		dpg.set_axis_limits("fft_plot_x_axis", start, end)
		self.tx_band.update(tx/1e6, self.other.is_running(), start, end)
		self.rx_band.update(rx/1e6, self.is_running(), start, end)

	def start_radio(self, uri, gain):

		self.constellation_plot_queue.clear()
		self.eye_plot_queue.clear()
		self.num_packets = 0
		dpg.set_value(self.received_text, "")

		receiver = Receiver(uri, self.center_frequency, gain)
		receiver.start()

		return receiver

	def update(self):

		Section.update(self)
		self.show_bands()

		if(self.radio is None):
			return

		# Update FFT
		self.fft_xAxis = np.fft.fftshift(np.fft.fftfreq(Receiver.fftSize, 1/Receiver.samp_rate) + self.center_frequency.value)/1e6 # (size, timestep)
		while(not self.radio.fft_output_buffer.empty()):
			dpg.set_value("fft_plot", [self.fft_xAxis, self.radio.fft_output_buffer.get()])

		# Update IQ plot
		if(not self.radio.mm_iq_output_buffer.empty()):

			while(not self.radio.mm_iq_output_buffer.empty()):
				self.constellation_plot_queue.extend(self.radio.mm_iq_output_buffer.get())

			x_data = [np.real(sample) for sample in self.constellation_plot_queue]
			y_data = [np.imag(sample) for sample in self.constellation_plot_queue]

			dpg.set_value("iq_plot", [x_data, y_data])

		# Update eye plot
		if(not self.radio.eye_output_buffer.empty()):

			while(not self.radio.eye_output_buffer.empty()):
				self.eye_plot_queue.extend(self.radio.eye_output_buffer.get())

			traces = np.array(self.eye_plot_queue)
			traces = np.column_stack((traces, np.full(len(traces), np.nan)))
			dpg.set_value("eye_plot", [np.tile(self.eye_xAxis, len(traces)), traces.ravel()])

		# Update text
		while(not self.radio.text_output_buffer.empty()):
			text = self.radio.text_output_buffer.get()
			self.num_packets += 1
			dpg.set_value(self.received_text, "%d packets. The last one says: %s"%(self.num_packets, text))


if __name__ == "__main__":

	set_start_method("spawn") # Every process starts from zero, without a copy of this window. Windows always does it like this

	dpg.create_context()
	dpg.configure_app(manual_callback_management=True) # The functions of the buttons and the mouse run in the loop below, never in the middle of a frame
	dpg.create_viewport(title='BPSK Modem - 2025', width=1440, height=950)
	dpg.setup_dearpygui()

	with dpg.theme() as disabled_theme: # Grey out the settings that cannot be changed now
		for item in (dpg.mvInputText, dpg.mvInputDouble):
			with dpg.theme_component(item, enabled_state=False):
				dpg.add_theme_color(dpg.mvThemeCol_Text, (130, 130, 130))
	dpg.bind_theme(disabled_theme)

	with dpg.window(tag="modem_window"):
		with dpg.group(horizontal=True):
			with dpg.group():
				with dpg.child_window(width=330, height=290):
					transmitter = TransmitterSection()
				with dpg.child_window(width=330, height=-1):
					receiver = ReceiverSection()
			with dpg.group():
				receiver.add_plots()

	transmitter.other = receiver
	receiver.other = transmitter

	dpg.set_primary_window("modem_window", True)
	dpg.show_viewport()

	rendering_time = 0
	frame_counter = 0
	start_time = time.time()

	try:
		while dpg.is_dearpygui_running():

			dpg.run_callbacks(dpg.get_callback_queue())
			transmitter.update()
			receiver.update()
			dpg.render_dearpygui_frame()

			elapsed = time.time() - start_time
			rendering_time += elapsed
			frame_counter+=1

			if(frame_counter == 100):
				fps = 1/(rendering_time/frame_counter)
				dpg.set_value("fps_tag", "Fps: %.2f"%fps)
				rendering_time = 0
				frame_counter = 0

			start_time = time.time()

	finally: # Also after an error, so that it never stays on air
		transmitter.stop()
		receiver.stop()
		dpg.destroy_context()
