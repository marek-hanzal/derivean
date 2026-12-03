#pragma once

#include "mantle/fn/Mantle.hpp"

#include <span>
#include <vector>

namespace derivean::mantle {

double boundaryLayerRmsKelvin(double potentialKelvin, double surfaceKelvin);
void updateDeepTimeState(MantleState& mantle, double timeYears);
bool limitMantleAnomalies(const spectral::SpectralBasis& basis, std::span<double> anomaly, double maxAnomalyK);

bool advectMantleTemperature(const MantleState& mantle, const std::vector<double>& slabCooling,
                             double dtYears, std::span<const double> plateVelEast,
                             std::span<const double> plateVelNorth,
                             std::vector<double>& nextTemp,
                             spectral::SpectralWorkspace* ws, core::Workers* workers);

void computeDynamicTopographyFromSpectral(const spectral::SpectralBasis& b,
                                          const std::vector<double>& tRe,
                                          const std::vector<double>& tIm,
                                          std::vector<double>& outGrid,
                                          spectral::SpectralWorkspace* ws = nullptr);

void stepMantlePlumes(MantleState& mantle, const MantleLidCooling& cooling, double dtYears, double uConvMPerYr);

double computeMantleStokesScale(double potentialKelvin, double surfaceKelvin);
void zeroMantleFlow(MantleState& mantle);
void scaleMantleVelocity(MantleState& mantle, double factor);
void solveStokesFromSpectral(MantleState& mantle, const std::vector<double>& tRe,
                             const std::vector<double>& tIm, double stokesScale,
                             spectral::SpectralWorkspace* ws = nullptr);
void solveStokesVelocityField(MantleState& mantle, double stokesScale,
                              spectral::SpectralWorkspace* ws = nullptr);

MantleInterpolation mantleInterpolationLatLon(const spectral::SpectralBasis& b, double lat, double lon);
geometry::Vec3 nodeVelocityEcef(const spectral::SpectralBasis& b, std::span<const double> eastField,
                                std::span<const double> northField, int idx);

} // namespace derivean::mantle
