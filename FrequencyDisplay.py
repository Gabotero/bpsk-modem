# The frequency of the transmitter or the receiver in big digits, for the window (Modem.py)

import dearpygui.dearpygui as dpg

class FrequencyDisplay:

	# The mouse wheel changes the digit under the pointer, and a click opens a box to type another frequency

	min_frequency = 70000000 # [Hz]. The range of the radio chip in the Pluto
	max_frequency = 6000000000

	# Every digit has 7 bars (x1,y1, x2,y2 in pixels). Each number lights up some of them
	bars = ((2,0, 12,0), (0,2, 0,11), (14,2, 14,11), (2,13, 12,13), (0,15, 0,24), (14,15, 14,24), (2,26, 12,26))
	numbers = ("1110111", "0010010", "1011101", "1011011", "0111010", "1101011", "1101111", "1010010", "1111111", "1111011")

	positions = (6, 28, 50, 72, 102, 124, 146, 176, 198, 220) # Where the 10 digits start: 4 for the MHz, 3 for the kHz and 3 for the Hz

	def __init__(self, frequency, color):

		self.color = color

		with dpg.child_window(height=40, border=False) as frame: # The box takes the place of the digits, and the rest of the section does not move
			with dpg.drawlist(width=300, height=40) as self.display:
				self.highlight = dpg.draw_rectangle((0, 0), (0, 0), color=(0, 0, 0, 0), fill=(70, 70, 76), rounding=3)
				self.digits = [[dpg.draw_line((x + x1, 7 + y1), (x + x2, 7 + y2), thickness=3) for x1, y1, x2, y2 in self.bars] for x in self.positions]
				dpg.draw_circle((94, 33), 2, color=color, fill=color)
				dpg.draw_text((244, 21), "MHz", color=color, size=13)
			self.box = dpg.add_input_text(label="MHz, then Enter", width=170, show=False)

		with dpg.tooltip(frame, delay=0.8, hide_on_activity=True) as self.hint: # Until the digits are used for the first time
			dpg.add_text("Scroll on a digit to change it, or click to type a frequency")

		with dpg.item_handler_registry() as display_events:
			dpg.add_item_clicked_handler(dpg.mvMouseButton_Left, callback=self.open_box)
		dpg.bind_item_handler_registry(self.display, display_events)

		with dpg.item_handler_registry() as box_events:
			dpg.add_item_deactivated_handler(callback=self.close_box)
		dpg.bind_item_handler_registry(self.box, box_events)

		with dpg.handler_registry():
			dpg.add_mouse_wheel_handler(callback=self.scroll)

		self.set_frequency(frequency)

	def set_frequency(self, frequency):

		if(not self.min_frequency <= frequency <= self.max_frequency): # It stays where it was
			return

		self.frequency = frequency

		for digit, character in zip(self.digits, "%10d"%self.frequency): # With spaces in front when it has fewer digits
			lit = "0000000" if character == " " else self.numbers[int(character)]
			for bar, on in zip(digit, lit):
				dpg.configure_item(bar, color=self.color if on == "1" else (55, 55, 58))

	def digit_under_pointer(self): # 0 is the first one and 9 the last one, the Hz. None if the pointer is not on a digit

		if(dpg.is_item_hovered(self.display)):
			for i, x in enumerate(self.positions):
				if(x - 4 <= dpg.get_drawing_mouse_pos()[0] < x + 18):
					return i

	def scroll(self, sender, clicks):

		digit = self.digit_under_pointer()
		if(digit is not None):
			self.set_frequency(self.frequency + clicks*10**(9 - digit))
			dpg.hide_item(self.hint)

	def open_box(self):

		dpg.configure_item(self.box, hint="%.6f"%(self.frequency/1e6)) # In gray, until something is typed
		dpg.set_value(self.box, "")
		dpg.hide_item(self.hint)
		dpg.hide_item(self.display)
		dpg.show_item(self.box)
		dpg.focus_item(self.box)

	def close_box(self): # After Enter, Esc or a click somewhere else. Never while typing, because the radio may be running

		try:
			self.set_frequency(round(float(dpg.get_value(self.box).replace(",", ".").replace(" ", ""))*1e6))
		except (ValueError, OverflowError): # Not a number
			pass

		dpg.hide_item(self.box)
		dpg.show_item(self.display)

	def update(self): # Called for every frame

		digit = self.digit_under_pointer()
		dpg.configure_item(self.highlight, show=digit is not None)
		if(digit is not None):
			x = self.positions[digit]
			dpg.configure_item(self.highlight, pmin=(x - 4, 1), pmax=(x + 18, 39))
