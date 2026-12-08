#pragma once

#include "planet/mantle/type/PlanetMantleDiffusionChebyshevCache.hpp"
#include "planet/mantle/type/PlanetMantleDiffusionStencil.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <vector>

namespace derivean::render::simulation {

// Computes a tight upper bound [1/m^2] on the largest eigenvalue of the conservative SCVT finite-volume
// Laplacian operator M^-1 K via symmetric Lanczos iteration clamped by the Gershgorin bound
// (Lanczos 1950; Gershgorin 1931; Droniou 2014).
double computePlanetLaplacianSpectralBoundPerSquareMeter(
    const derivean::simulation::sphere::VoronoiSphereGrid& planetGrid
) noexcept;

// Builds cache-aligned 64-byte per-cell diffusion stencils storing normalized edge weights
// (2 * L_e / (d_e * spectralBound * meanCellArea)) and 48-bit relative inverse area (meanCellArea / A_i).
std::vector<PlanetMantleDiffusionStencil> buildPlanetMantleDiffusionStencils(
    const derivean::simulation::sphere::VoronoiSphereGrid& planetGrid,
    double spectralBoundPerSquareMeter
);

// Updates (or reuses) cached 1D Chebyshev matrix-exponential weights for upper, lower, and coupled
// screened-Helmholtz broad inhibition mantle diffusion (Tal-Ezer & Kosloff 1984; Bergamaschi & Vianello 2000).
void updatePlanetMantleDiffusionChebyshevCache(
    PlanetMantleDiffusionChebyshevCache& cache,
    double stepDeltaSeconds,
    double upperDiffusivitySquareMetersPerSecond,
    double lowerDiffusivitySquareMetersPerSecond,
    double broadDiffusivitySquareMetersPerSecond,
    double broadInhibitionLengthMeters,
    double spectralBoundPerSquareMeter
);

} // namespace derivean::render::simulation
