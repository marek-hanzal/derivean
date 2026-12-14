"""Reproduce the spectral probes with the original 1 nm observer CSV (docs/credits.md)."""

import csv
import hashlib
import math
from pathlib import Path
import sys


def integrate(temperature_kelvin, observer, spacing_nanometers):
    # Evaluate Planck's frequency form, using |d frequency / d wavelength| = c / wavelength².
    speed = 299792458
    planck = 6.62607015e-34
    boltzmann = 1.380649e-23
    samples = []
    for wavelength, first, second, third in observer[::spacing_nanometers]:
        meters = wavelength * 1e-9
        frequency = speed / meters
        spectral = 2 * planck * frequency**3 / speed**2 / math.expm1(planck * frequency / (boltzmann * temperature_kelvin))
        weight = spectral * speed / meters**2 * spacing_nanometers * 1e-9
        samples.append((weight * first, weight * second, weight * third))
    first, second, third = map(math.fsum, zip(*samples))
    return (3.2406255 * first - 1.537208 * second - 0.4986286 * third,
            -0.9689307 * first + 1.8757561 * second + 0.0415175 * third,
            0.0557101 * first - 0.2040211 * second + 1.0569959 * third)


def main(source):
    if hashlib.sha256(source.read_bytes()).hexdigest() != 'fa663e3535a7e0763a745993a1f0a192eb0275ac46ad2d1befd7626841e713c1':
        raise ValueError('Expected CIE_xyz_1931_2deg.csv from the CIE 2019 data set')
    observer = [tuple(map(float, row)) for row in csv.reader(source.read_text().splitlines())]
    for temperature in (300, 600, 800, 1000, 1300, 1500, 1811, 1900, 2000, 2200, 2400, 2500, 3000, 5772, 6500):
        reference = integrate(temperature, observer, 1)
        print(f'{temperature} K | 1 nm signed linear channels [W/(m² sr)] {reference}')
        for spacing in (2, 5, 10):
            actual = integrate(temperature, observer, spacing)
            error = max(abs(value - expected) for value, expected in zip(actual, reference)) / max(reference)
            print(f'  {spacing} nm | peak-relative error {error:.6g} | {actual}')


if __name__ == '__main__':
    main(Path(sys.argv[1]))
