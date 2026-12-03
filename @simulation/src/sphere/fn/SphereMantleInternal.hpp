#pragma once

#include "sphere/fn/SphereMantle.hpp"

#include <span>
#include <vector>

namespace derivean::sim {

double computeMantleStokesScale(double potentialKelvin, double surfaceKelvin);
void zeroMantleFlow(SphereMantle& mantle);
void scaleMantleVelocity(SphereMantle& mantle, double factor);
void solveStokesFromSpectral(SphereMantle& mantle, const std::vector<double>& tRe,
                             const std::vector<double>& tIm, double stokesScale,
                             spectral::SpectralWorkspace* ws = nullptr);
void solveStokesVelocityField(SphereMantle& mantle, double stokesScale,
                              spectral::SpectralWorkspace* ws = nullptr);
MantleInterpolation mantleInterpolationLatLon(const spectral::SpectralBasis& b, double lat, double lon);
geometry::Vec3 nodeVelocityEcef(const spectral::SpectralBasis& b, std::span<const double> eastField,
                      std::span<const double> northField, int idx);

} // namespace derivean::sim
