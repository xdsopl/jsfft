# Mixed Radix Decimation in Time FFT in JavaScript

## Supported Transform Lengths

This FFT implementation supports any transform length. The factors 2, 3 and 4 have their own butterflies, all larger prime factors share a generic one. Its cost grows with the size of the prime factor, so lengths with only small prime factors, such as 256 (2⁸) and 44100 (2²·3²·5²·7²), are the fastest.

## Short Time Fourier Transform

A new spectrum is ready every `length` samples by default. Short bursts can get lost that way, so use a hop of `length / 2` to catch them.

![STFT of a frequency sweep](sweep.png)
