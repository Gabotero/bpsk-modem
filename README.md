# BPSK Transmitter and Receiver for PlutoSDR

This repository contains a basic implementation of a BPSK transmitter and receiver designed for use with the PlutoSDR platform. The code enables simple packet transmission and reception, including flow synchronization using a defined sync word.

## Overview

- **Transmitter**: Generates BPSK modulated signals based on input bit sequences or text.  
  **Note:** The transmitter is very simple and needs polishing.

- **Receiver**: Performs BPSK demodulation, including synchronization using a predefined sync word to handle basic packet framing.

## Background and Source

This project is based on the code by Paulo Dutra (PU4THZ) from this post:  
https://x.com/DutraCGI/status/1649999065474641924

### Bug Fix

I corrected a bug in the original implementation that caused the Mueller-Muller loop to lose lock of the timing synchronization, adversely affecting the stability and accuracy of the receiver’s timing recovery. This fix improves the robustness of the synchronization and packet handling.

You can read more about the bug here:  
https://x.com/gaoterop/status/1760787898398343671

## Usage

The code is intended to be used with PlutoSDR hardware. It provides a foundation for experimenting with BPSK modulation and demodulation with packet synchronization.

Run `python Modem.py`. It controls one Pluto, which can transmit and receive at the same time. Its window has a section for each, with its own settings and start button:

1. Both sections open with the usual address of a Pluto, 192.168.2.1. If yours has another one, write it in both.
2. Press **Start transmitting** and **Start receiving**, in any order.
3. The big digits are the frequency of each section, and they can be changed at any time, also while it runs. Turn the mouse wheel over a digit to change it, or click on them to type a frequency in MHz.

The spectrum shows both frequencies: a line at each one, and around it the band that the signal takes up. The transmitter is orange and the receiver is blue, and they are dim while they are stopped. The view is centred on the receiver. If the transmitter is too far for the receiver to hear it, its label stays at the edge.

`Transmitter.py` and `Receiver.py` contain the two halves and are not run on their own.

## YouTube Video

Click on the image below to watch a video of the modem in action.

[![Project Overview Video](preview.png)](https://www.youtube.com/watch?v=D5am6joYfPs)  


---

Gabriel
