{-# LANGUAGE BangPatterns #-}
{- |
Source separation, stated purely.

  THEORY
  ------
  A signal is a function from time to a number; here, a finite list of samples.

  Two sources s = (s1, s2) reach two microphones as a linear mixture

        x = A s + noise            A :: 2x2 matrix, unknown

  Separation means finding B with  B x ~ s.  If A were known, B = inverse A and
  the answer is exact.  When A is unknown it can still be found, but only under
  assumptions, and only up to two ambiguities that no method can remove:

    * order  - nothing says which output is "source 1";
    * scale  - (2A)(s/2) = A s, so loudness and sign are not recoverable.

  The assumptions (independent component analysis):

    1. the sources are statistically independent;
    2. at most one of them is Gaussian;
    3. there are at least as many microphones as sources.

  The method has two pure stages:

    whiten :  rotate and scale x so its covariance is the identity.  After this
              the remaining unknown is a single rotation.
    rotate :  pick the rotation that makes the outputs as non-Gaussian as
              possible (FastICA fixed point, g = tanh).

  WHAT THE THEORY DOES NOT GIVE YOU
  ---------------------------------
    * A separator returns as many outputs as you ask for.  It has no output
      that means "there was only one source".  Experiment 2 below shows this.
    * One microphone breaks assumption 3.  This method then has nothing to work
      with, and single-microphone separators fall back on trained guesses.
    * "Perfect" separation needs noiseless microphones that differ.  Experiment
      3 shows quality falling as the two microphones become alike.
-}
module Main (main) where

import Data.List (foldl', scanl')
import Data.Word (Word32)
import Text.Printf (printf)

type Signal = [Double]
type Vec2   = (Double, Double)

sampleRate :: Double
sampleRate = 16000

numSamples :: Int
numSamples = 32000            -- two seconds

times :: [Double]
times = [ fromIntegral n / sampleRate | n <- [0 .. numSamples - 1] ]

-- ---------------------------------------------------------------------------
-- Deterministic noise, so every port of this file produces the same numbers.

noise :: Word32 -> Signal     -- uniform in [-1, 1)
noise seed = [ fromIntegral s / 2147483648 - 1 | s <- tail (iterate step seed) ]
  where step s = s * 1664525 + 1013904223          -- wraps modulo 2^32

-- ---------------------------------------------------------------------------
-- A voice, by the source-filter model: the larynx makes a buzz rich in
-- harmonics (the source), the throat and mouth resonate at a few formant
-- frequencies (the filter), and loudness rises and falls in syllables.

data Voice = Voice
  { pitch    :: Double                 -- Hz, set by the vocal folds
  , vibrato  :: Double                 -- Hz
  , formants :: [(Double, Double)]     -- (centre Hz, bandwidth Hz), set by the tract
  , syllable :: Double                 -- Hz
  , phase0   :: Double
  , breath   :: Word32                 -- noise seed
  }

lowVoice, highVoice :: Voice
lowVoice  = Voice 110 5.0 [(700, 110), (1220, 120), (2600, 160)] 2.3 0 12345   -- "ah"
highVoice = Voice 210 5.7 [(310,  90), (2020, 130), (2960, 170)] 3.1 1 67890   -- "ee"

buzz :: Voice -> Signal
buzz v = zipWith (\p b -> (2 * (p - fromIntegral (floor p :: Int)) - 1) + 0.02 * b)
                 phases (noise (breath v))
  where steps  = [ pitch v * (1 + 0.03 * sin (2 * pi * vibrato v * t)) / sampleRate | t <- times ]
        phases = tail (scanl' (+) 0 steps)

resonator :: (Double, Double) -> Signal -> Signal
resonator (f, bw) = go 0 0
  where r  = exp (negate pi * bw / sampleRate)
        a1 = 2 * r * cos (2 * pi * f / sampleRate)
        a2 = r * r
        go _ _ [] = []
        go !y1 !y2 (x : xs) = let !y = x + a1 * y1 - a2 * y2 in y : go y y1 xs

voice :: Voice -> Signal
voice v = standardise (zipWith (*) envelope tract)
  where source   = buzz v
        tract    = foldl1 (zipWith (+)) [ resonator fb source | fb <- formants v ]
        envelope = [ 0.15 + 0.85 * e * e
                   | t <- times
                   , let e = 0.5 * (1 + sin (2 * pi * syllable v * t + phase0 v)) ]

-- ---------------------------------------------------------------------------
-- Small statistics.

total :: Signal -> Double
total = foldl' (+) 0

mean :: Signal -> Double
mean xs = total xs / fromIntegral (length xs)

standardise :: Signal -> Signal              -- zero mean, unit variance
standardise xs = [ (x - m) / sd | x <- xs ]
  where m  = mean xs
        sd = sqrt (mean [ (x - m) * (x - m) | x <- xs ])

inner :: Signal -> Signal -> Double          -- mean of the product
inner xs ys = mean (zipWith (*) xs ys)

-- ---------------------------------------------------------------------------
-- Mixing: two microphones hear two sources, plus a little hiss of their own.

micHiss :: Double
micHiss = 0.003

-- | @difference@ runs from 0 (both microphones hear the same blend) to 1.
mixingMatrix :: Double -> (Vec2, Vec2)
mixingMatrix d = ((1, 0.6), (1 - 0.5 * d, 0.6 + 0.4 * d))

mix :: (Vec2, Vec2) -> Signal -> Signal -> (Signal, Signal)
mix ((a, b), (c, d)) s1 s2 =
  ( zipWith3 (\p q n -> a * p + b * q + micHiss * n) s1 s2 (noise 111)
  , zipWith3 (\p q n -> c * p + d * q + micHiss * n) s1 s2 (noise 222) )

-- ---------------------------------------------------------------------------
-- Stage 1: whitening.  Returns the whitened pairs and the two eigenvalues.

whiten :: (Signal, Signal) -> ([Vec2], Vec2)
whiten (x1, x2) = (zs, (l1, l2))
  where m1 = mean x1
        m2 = mean x2
        c1 = [ x - m1 | x <- x1 ]
        c2 = [ x - m2 | x <- x2 ]
        c11 = inner c1 c1
        c12 = inner c1 c2
        c22 = inner c2 c2
        half = (c11 - c22) / 2
        l1 = (c11 + c22) / 2 + sqrt (half * half + c12 * c12)
        l2 = (c11 * c22 - c12 * c12) / l1
        (vx, vy) = unit (l1 - c22, c12)             -- eigenvector for l1
        k1 = 1 / sqrt l1
        k2 = 1 / sqrt l2
        zs = zipWith (\p q -> (k1 * (vx * p + vy * q), k2 * (vx * q - vy * p))) c1 c2

unit :: Vec2 -> Vec2
unit (x, y) = (x / m, y / m) where m = sqrt (x * x + y * y)

-- ---------------------------------------------------------------------------
-- Stage 2: find the rotation.  One FastICA step:
--     w  <-  E[ z g(w.z) ]  -  E[ g'(w.z) ] w ,   g = tanh,  then renormalise.

icaStep :: [Vec2] -> Vec2 -> Vec2
icaStep zs (wx, wy) = unit (ax / n - gm * wx, ay / n - gm * wy)
  where (ax, ay, gs) = foldl' acc (0, 0, 0) zs
        acc (!a, !b, !c) (z1, z2) =
          let g = tanh (wx * z1 + wy * z2) in (a + z1 * g, b + z2 * g, c + (1 - g * g))
        n  = fromIntegral (length zs)
        gm = gs / n

icaIterations :: Int
icaIterations = 100

rotation :: [Vec2] -> Vec2
rotation zs = orient (iterate (icaStep zs) (0.6, 0.8) !! icaIterations)
  where orient (x, y) | x < 0 || (x == 0 && y < 0) = (negate x, negate y)
                      | otherwise                  = (x, y)

-- | The whole separator: two microphone signals in, two estimates out.
separate :: (Signal, Signal) -> ((Signal, Signal), Vec2)
separate mics = ((y1, y2), eigs)
  where (zs, eigs) = whiten mics
        (wx, wy)   = rotation zs
        y1 = [ wx * z1 + wy * z2 | (z1, z2) <- zs ]
        y2 = [ wx * z2 - wy * z1 | (z1, z2) <- zs ]

-- ---------------------------------------------------------------------------
-- Scoring against the known sources (only possible because we made them).

-- | How strongly a signal is one source rather than the other, in decibels,
--   and which source it is closest to (1 or 2).
purity :: Signal -> Signal -> Signal -> (Double, Int)
purity s1 s2 y
  | abs c1 >= abs c2 = (dB (c1 * c1 / (c2 * c2)), 1)
  | otherwise        = (dB (c2 * c2 / (c1 * c1)), 2)
  where c1 = inner (standardise y) s1
        c2 = inner (standardise y) s2

dB :: Double -> Double
dB r = 10 * logBase 10 r

checksum :: Signal -> Double
checksum ys = mean (zipWith (\y k -> y * fromIntegral ((k `mod` 7) + 1)) ys [0 :: Int ..])

-- ---------------------------------------------------------------------------

main :: IO ()
main = do
  let s1 = voice lowVoice
      s2 = voice highVoice

  -- Experiment 1: two voices, two different microphones.
  let mics@(x1, x2) = mix (mixingMatrix 1) s1 s2
      ((y1, y2), _) = separate mics
      report name sig = let (p, k) = purity s1 s2 sig
                        in printf "%s purity_dB %.6f closest_source %d\n" (name :: String) p k
  putStrLn "experiment 1: two voices, two microphones"
  report "mic1" x1
  report "mic2" x2
  report "out1" y1
  report "out2" y2
  printf "out1 checksum %.10f\n" (checksum y1)
  printf "out2 checksum %.10f\n" (checksum y2)

  -- Experiment 2 (control): ONE voice, two microphones.  Still two outputs.
  let silent = map (const 0) s1
      ((u1, u2), (e1, e2)) = separate (mix ((1, 0), (0.5, 0)) s1 silent)
  putStrLn "experiment 2: one voice only, separator still asked for two"
  printf "out1 correlation_with_voice %.6f\n" (inner (standardise u1) s1)
  printf "out2 correlation_with_voice %.6f\n" (inner (standardise u2) s1)
  printf "out2 is microphone hiss amplified by_dB %.3f\n" (dB (1 / e2))
  printf "eigenvalues %.10f %.12f\n" e1 e2
  printf "out2 checksum %.10f\n" (checksum u2)

  -- Experiment 3: quality against how different the microphones are.
  putStrLn "experiment 3: microphone difference against purity of the worse output"
  mapM_ (\d -> do
            let ((a, b), _) = separate (mix (mixingMatrix d) s1 s2)
                worst = min (fst (purity s1 s2 a)) (fst (purity s1 s2 b))
            printf "difference %.3f worst_purity_dB %.6f\n" d worst)
        [1, 0.3, 0.1, 0.03, 0.01, 0.003 :: Double]
