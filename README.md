# Signal source separation

Two ways to pull mixed voices apart, each tested on mixtures whose true sources are known.

| Method | Microphones needed | Where it lives | Result on the test voices |
|---|---|---|---|
| Independent component analysis (whiten, then FastICA) | as many as there are voices | `haskell/Separate.hs`, `python/separate.py`, `docs/index.html` | 28 dB and 43 dB purity, from 5 to 6 dB in the raw microphones |
| Moving harmonic grid | one | `docs/index.html` only | 7 to 15 dB match when the pitches are well apart; fails near the octave |

The test voices are synthetic: a larynx buzz through three mouth resonances, with vibrato and
syllable-like loudness. They contain no unpitched sounds such as "s" or "t", so real speech will do worse.

## The theory, briefly

**Two microphones.** The microphones hear `x = A s + noise`, with `A` unknown. Whitening `x` removes
everything except one unknown rotation. FastICA picks the rotation that makes the outputs least
Gaussian. That recovers the sources up to order and scale, provided the sources are independent,
at most one is Gaussian, and there are at least as many microphones as sources. The full statement
is in the header of `haskell/Separate.hs`.

**One microphone.** A voiced sound has its harmonics on a grid `L_n(t) = n * Delta(t)`, where
`Delta(t)` is the pitch. This is the moving grid `L_n(t) = n*Delta(t) + phi(t)` from
Eurorack-Onwards with `phi = 0`. About sixty times a second the method fits the grid that best
explains the spectrum, removes it, fits a second, then gives each frequency bin to the grid it
sits closest to. The standard names for this are harmonic sieve and sinusoidal modelling.

## What these methods cannot do

- **Perfect separation.** Neither is perfect, and the one-microphone method is crude.
- **Say how many sources there were.** The two-microphone method always returns two outputs. With
  one voice in the room its second output is microphone hiss amplified by 55 dB, and nothing in the
  method marks it as not real.
- **Prove there was only one voice.** The one-microphone method never reported a false second grid
  in the six single-voice tests, but with two voices present it found both in only about half the
  frames (11% at the octave). Finding one grid is not evidence of one voice.
- **Identify a speaker.** Nothing here says whose a voice is.
- **Work past the octave.** When one pitch is double the other, every level of one grid lies on
  the other and position alone cannot split them.

## Measured results

Two microphones (`tests/expected_output.txt`, identical from Haskell, Python and the page):

| Signal | Purity |
|---|---|
| microphone 1 | 4.8 dB |
| microphone 2 | 6.5 dB |
| output 1 | 28.0 dB |
| output 2 | 43.3 dB |

Purity is how much stronger one voice is than the other in a signal; 20 dB is 100 to 1 in power.
Quality holds as the microphones become alike until they are about 0.3% different, where it
drops to 11 dB.

One microphone, lower voice at 110 Hz. Match is how closely an output follows the true voice;
the raw mix scores about 0 dB.

| Higher voice | Lower voice match | Higher voice match | Frames with two grids found |
|---|---|---|---|
| 140 Hz | 13.4 dB | 8.8 dB | 48% |
| 150 Hz | 10.5 dB | 7.4 dB | 47% |
| 165 Hz | 6.9 dB | 3.3 dB | 31% |
| 185 Hz | 13.4 dB | 9.5 dB | 51% |
| 200 Hz | 8.1 dB | 6.6 dB | 43% |
| 210 Hz | 2.8 dB | -0.5 dB | 20% |
| 220 Hz (octave) | 2.2 dB | -3.4 dB | 11% |
| 240 Hz | 4.4 dB | 2.0 dB | 37% |
| 260 Hz | 11.5 dB | 7.3 dB | 55% |

A further failure: with voices at 95 and 250 Hz it placed the higher grid near 281 Hz and
separated almost nothing.

## Run it

```sh
# Haskell (GHC 9.4 or later, base only)
ghc -O2 -o separate haskell/Separate.hs && ./separate

# Python 3.8 or later, standard library only
python3 python/separate.py

# Compare the page's JavaScript port with the Haskell output, and print the one-microphone table
node tests/check.js
```

The demo page is `docs/index.html`. Open it in a browser, or serve the `docs` folder with GitHub Pages.

## Status

- The Haskell, Python and JavaScript versions of the two-microphone separator print the same
  20 lines, digit for digit.
- The one-microphone method exists only in JavaScript inside the page. There is no Haskell or
  Python version yet.
- The sound was checked numerically, not by ear.
- Not yet done: using the timing of the glottal pulses as well as harmonic position, a multi-model
  voice, and tests on recorded speech.
