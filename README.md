# BPSK Transmitter and Receiver for PlutoSDR

A basic BPSK modem in Python for the PlutoSDR. One Pluto can transmit and receive at the same time, and one window controls both.

![The window of the modem: the settings on the left, the spectrum, the constellation and the eye diagram](window.png)

*Running on a Pluto+, with the signal looped back inside the chip.*

## Overview

- **Signal**: BPSK at 9600 baud, with root raised cosine filters (roll-off 0.35) at both ends. It takes up 13 kHz.
- **Packet**: a 64-bit sync word followed by 12 characters of text.
- **Transmitter**: sends the same packet over and over. It can add a residual carrier, to see how visible it is in the spectrum.
- **Receiver**: applies the matched filter and an AGC, recovers the timing (Mueller and Muller) and the carrier (Costas loop), and finds the start of each packet with the sync word.

## Installation

You need a PlutoSDR or a Pluto+, and Python 3.8 to 3.12. It has been tested on Windows 11 with Python 3.10.

1. Install libiio, the library that talks to the Pluto.
   - **Windows**: install the [USB driver of the Pluto](https://github.com/analogdevicesinc/plutosdr-m2k-drivers-win/releases/latest) and then `libiio-0.25.gb6028fd-setup.exe` from the [libiio 0.25 page](https://github.com/analogdevicesinc/libiio/releases/tag/v0.25).
   - **Debian and Ubuntu**: `sudo apt install libiio0`

2. Install the Python packages. Keep these versions: `pylibiio` 1.0 is made for libiio 1.0, which is very different.

   ```
   pip install dearpygui==1.10.1 pyadi-iio==0.0.16 pylibiio==0.25 numpy scipy
   ```

## Usage

Run `python Modem.py`. The window has a section for the transmitter and another one for the receiver, each with its own settings and start button:

1. Both sections open with the usual address of a Pluto, `ip:192.168.2.1`. If yours has another one, write it in both.
2. Press **Start transmitting** and **Start receiving**, in any order. The text that arrives is shown below the button of the receiver.
3. The big digits are the frequency of each section, and they can be changed at any time, also while it runs. Turn the mouse wheel over a digit to change it, or click on them to type a frequency in MHz.
4. The slider sets the level of the residual carrier, also while it transmits. At 0 there is no carrier, and at 1 it is as strong as the symbols. With a single Pluto, tune the receiver a few hundred Hz away from the transmitter to see it, because the chip removes whatever is exactly in the centre.

The spectrum shows both frequencies: a line at each one, and around it the band that the signal takes up. The transmitter is orange and the receiver is blue, and they are dim while they are stopped. The view is centred on the receiver. If the transmitter is too far for the receiver to hear it, its label stays at the edge.

`Transmitter.py` and `Receiver.py` contain the two halves and are not run on their own.

### Cables and antennas

- For a first test you need neither. With nothing connected, a Pluto+ receives its own signal through what leaks inside the board.
- With a cable from the transmitter to the receiver, put a 30 dB attenuator in between. The transmitter starts at full power (a gain of 0 dB), which is more than the input of the receiver is rated for.
- With antennas, use only the frequencies and the power that you are allowed to use.

## Not done yet

- The transmitter always sends the same text. To change it, edit `self.message` in `Transmitter.py`. It has to be 12 characters long, because the receiver expects that length.
- There is no error detection or correction.
- There is no coarse frequency correction. The receiver only locks if it is within about 1 kHz of the transmitter, so with two Plutos it may have to be tuned by hand.
- This version has only been tested with one Pluto+, without antennas.

## Background and Source

This project is based on the code by Paulo Dutra (PU4THZ) from this post:  
https://x.com/DutraCGI/status/1649999065474641924

Paulo also suggested the root raised cosine filters at both ends, in [this issue](https://github.com/Gabotero/bpsk-modem/issues/1).

### Bug Fix

I corrected a bug in the original implementation that caused the Mueller and Muller loop to lose lock of the timing synchronization. The estimate of the timing started again with every new block of samples, instead of continuing from the previous one.

You can read more about the bug here:  
https://x.com/gaoterop/status/1760787898398343671

## YouTube Video

Click on the image below to watch a video of an earlier version of the modem in action.

[![Video of an earlier version of the modem](preview.png)](https://www.youtube.com/watch?v=D5am6joYfPs)

---

Gabriel
