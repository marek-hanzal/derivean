#pragma once

#include "sphere/type/SpectralAir.hpp"

namespace derivean::sim {

// Builds the Gauss-Legendre quadrature, orthonormal associated Legendre polynomials P_lm and
// their meridional derivatives dP_lm for triangular truncation T.
SpectralBasis makeSpectralBasis(int truncation);

// Forward spherical harmonic transform: grid (nLat × nLon) → triangular modes (re, im).
void toSpectral(const SpectralBasis& b, const std::vector<double>& grid, std::vector<double>& re, std::vector<double>& im);

// Inverse spherical harmonic transform: triangular modes (re, im) → grid (nLat × nLon).
void toGrid(const SpectralBasis& b, const std::vector<double>& re, const std::vector<double>& im, std::vector<double>& grid);

// Exact spectral curl wind u = -(1/R) ∂ψ/∂φ, v = +(1/(R cos φ)) ∂ψ/∂λ from streamfunction modes ψ_lm.
void windFromStream(const SpectralBasis& b, const std::vector<double>& psiRe, const std::vector<double>& psiIm,
                    std::vector<double>& eastWind, std::vector<double>& northWind);

// Exact spectral gradient u = +(1/(R cos φ)) ∂φ/∂λ, v = +(1/R) ∂φ/∂φ from scalar potential modes φ_lm.
void gradFromScalar(const SpectralBasis& b, const std::vector<double>& phiRe, const std::vector<double>& phiIm,
                    std::vector<double>& eastGrad, std::vector<double>& northGrad);

} // namespace derivean::sim
