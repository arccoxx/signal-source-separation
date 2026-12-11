"""Source separation: a line-for-line Python port of Separate.hs.

The theory is in the header of Separate.hs. In short: two microphones hear
x = A s + noise. Whitening removes everything except one unknown rotation, and
FastICA picks the rotation that makes the outputs least Gaussian. The result is
the sources up to order and scale, provided the sources are independent, not
both Gaussian, and there are at least as many microphones as sources.

Plain Python on purpose (no numpy): sums run left to right exactly as the
Haskell folds do, so the two programs can be compared digit for digit.
"""
from functools import reduce
from itertools import accumulate, islice
from math import cos, exp, floor, log10, pi, sin, sqrt, tanh
from typing import Iterator, List, NamedTuple, Tuple

Signal = List[float]
Vec2 = Tuple[float, float]

SAMPLE_RATE = 16000.0
NUM_SAMPLES = 32000
TIMES = [n / SAMPLE_RATE for n in range(NUM_SAMPLES)]


# --- deterministic noise ----------------------------------------------------

def noise(seed: int) -> Iterator[float]:
    """Uniform in [-1, 1). Same generator as the Haskell file."""
    s = seed
    while True:
        s = (s * 1664525 + 1013904223) & 0xFFFFFFFF
        yield s / 2147483648 - 1


# --- a voice: source-filter model -------------------------------------------

class Voice(NamedTuple):
    pitch: float
    vibrato: float
    formants: List[Tuple[float, float]]
    syllable: float
    phase0: float
    breath: int


LOW_VOICE = Voice(110, 5.0, [(700, 110), (1220, 120), (2600, 160)], 2.3, 0, 12345)
HIGH_VOICE = Voice(210, 5.7, [(310, 90), (2020, 130), (2960, 170)], 3.1, 1, 67890)


def buzz(v: Voice) -> Signal:
    steps = [v.pitch * (1 + 0.03 * sin(2 * pi * v.vibrato * t)) / SAMPLE_RATE for t in TIMES]
    phases = list(accumulate(steps, initial=0.0))[1:]
    return [(2 * (p - floor(p)) - 1) + 0.02 * b for p, b in zip(phases, noise(v.breath))]


def resonator(fb: Tuple[float, float], xs: Signal) -> Signal:
    f, bw = fb
    r = exp(-pi * bw / SAMPLE_RATE)
    a1 = 2 * r * cos(2 * pi * f / SAMPLE_RATE)
    a2 = r * r
    out, y1, y2 = [], 0.0, 0.0
    for x in xs:
        y = x + a1 * y1 - a2 * y2
        out.append(y)
        y1, y2 = y, y1
    return out


def voice(v: Voice) -> Signal:
    source = buzz(v)
    tract = reduce(lambda a, b: [p + q for p, q in zip(a, b)],
                   [resonator(fb, source) for fb in v.formants])
    envelope = []
    for t in TIMES:
        e = 0.5 * (1 + sin(2 * pi * v.syllable * t + v.phase0))
        envelope.append(0.15 + 0.85 * e * e)
    return standardise([e * x for e, x in zip(envelope, tract)])


# --- small statistics --------------------------------------------------------

def total(xs) -> float:
    return reduce(lambda a, b: a + b, xs, 0.0)   # left fold; built-in sum() rounds differently


def mean(xs: Signal) -> float:
    return total(xs) / len(xs)


def standardise(xs: Signal) -> Signal:
    m = mean(xs)
    sd = sqrt(mean([(x - m) * (x - m) for x in xs]))
    return [(x - m) / sd for x in xs]


def inner(xs: Signal, ys: Signal) -> float:
    return mean([x * y for x, y in zip(xs, ys)])


# --- mixing -------------------------------------------------------------------

MIC_HISS = 0.003


def mixing_matrix(d: float) -> Tuple[Vec2, Vec2]:
    return ((1, 0.6), (1 - 0.5 * d, 0.6 + 0.4 * d))


def mix(m: Tuple[Vec2, Vec2], s1: Signal, s2: Signal) -> Tuple[Signal, Signal]:
    (a, b), (c, d) = m
    x1 = [a * p + b * q + MIC_HISS * n for p, q, n in zip(s1, s2, noise(111))]
    x2 = [c * p + d * q + MIC_HISS * n for p, q, n in zip(s1, s2, noise(222))]
    return x1, x2


# --- stage 1: whitening -------------------------------------------------------

def unit(v: Vec2) -> Vec2:
    x, y = v
    m = sqrt(x * x + y * y)
    return (x / m, y / m)


def whiten(mics: Tuple[Signal, Signal]) -> Tuple[List[Vec2], Vec2]:
    x1, x2 = mics
    m1, m2 = mean(x1), mean(x2)
    c1 = [x - m1 for x in x1]
    c2 = [x - m2 for x in x2]
    c11, c12, c22 = inner(c1, c1), inner(c1, c2), inner(c2, c2)
    half = (c11 - c22) / 2
    l1 = (c11 + c22) / 2 + sqrt(half * half + c12 * c12)
    l2 = (c11 * c22 - c12 * c12) / l1
    vx, vy = unit((l1 - c22, c12))
    k1, k2 = 1 / sqrt(l1), 1 / sqrt(l2)
    zs = [(k1 * (vx * p + vy * q), k2 * (vx * q - vy * p)) for p, q in zip(c1, c2)]
    return zs, (l1, l2)


# --- stage 2: the rotation ----------------------------------------------------

def ica_step(zs: List[Vec2], w: Vec2) -> Vec2:
    wx, wy = w
    ax = ay = gs = 0.0
    for z1, z2 in zs:
        g = tanh(wx * z1 + wy * z2)
        ax += z1 * g
        ay += z2 * g
        gs += 1 - g * g
    n = len(zs)
    gm = gs / n
    return unit((ax / n - gm * wx, ay / n - gm * wy))


ICA_ITERATIONS = 100


def rotation(zs: List[Vec2]) -> Vec2:
    w = (0.6, 0.8)
    for _ in range(ICA_ITERATIONS):
        w = ica_step(zs, w)
    x, y = w
    return (-x, -y) if (x < 0 or (x == 0 and y < 0)) else (x, y)


def separate(mics: Tuple[Signal, Signal]) -> Tuple[Tuple[Signal, Signal], Vec2]:
    zs, eigs = whiten(mics)
    wx, wy = rotation(zs)
    y1 = [wx * z1 + wy * z2 for z1, z2 in zs]
    y2 = [wx * z2 - wy * z1 for z1, z2 in zs]
    return (y1, y2), eigs


# --- scoring against the known sources ---------------------------------------

def db(r: float) -> float:
    return 10 * log10(r)


def purity(s1: Signal, s2: Signal, y: Signal) -> Tuple[float, int]:
    ys = standardise(y)
    c1, c2 = inner(ys, s1), inner(ys, s2)
    if abs(c1) >= abs(c2):
        return db(c1 * c1 / (c2 * c2)), 1
    return db(c2 * c2 / (c1 * c1)), 2


def checksum(ys: Signal) -> float:
    return mean([y * ((k % 7) + 1) for k, y in enumerate(ys)])


def main() -> None:
    s1, s2 = voice(LOW_VOICE), voice(HIGH_VOICE)

    mics = mix(mixing_matrix(1), s1, s2)
    (y1, y2), _ = separate(mics)
    print("experiment 1: two voices, two microphones")
    for name, sig in (("mic1", mics[0]), ("mic2", mics[1]), ("out1", y1), ("out2", y2)):
        p, k = purity(s1, s2, sig)
        print("%s purity_dB %.6f closest_source %d" % (name, p, k))
    print("out1 checksum %.10f" % checksum(y1))
    print("out2 checksum %.10f" % checksum(y2))

    silent = [0.0 for _ in s1]
    (u1, u2), (e1, e2) = separate(mix(((1, 0), (0.5, 0)), s1, silent))
    print("experiment 2: one voice only, separator still asked for two")
    print("out1 correlation_with_voice %.6f" % inner(standardise(u1), s1))
    print("out2 correlation_with_voice %.6f" % inner(standardise(u2), s1))
    print("out2 is microphone hiss amplified by_dB %.3f" % db(1 / e2))
    print("eigenvalues %.10f %.12f" % (e1, e2))
    print("out2 checksum %.10f" % checksum(u2))

    print("experiment 3: microphone difference against purity of the worse output")
    for d in (1, 0.3, 0.1, 0.03, 0.01, 0.003):
        (a, b), _ = separate(mix(mixing_matrix(d), s1, s2))
        worst = min(purity(s1, s2, a)[0], purity(s1, s2, b)[0])
        print("difference %.3f worst_purity_dB %.6f" % (d, worst))


if __name__ == "__main__":
    main()
