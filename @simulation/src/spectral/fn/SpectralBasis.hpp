#pragma once

#include "spectral/type/SpectralBasis.hpp"

#include <memory>
#include <span>

namespace derivean::spectral {

// Builds the Gauss-Legendre quadrature, northern-hemisphere orthonormal P_lm / dP_lm,
// and precomputed radix-2 FFT tables for triangular truncation T.
SpectralBasis makeSpectralBasis(int truncation);
// Returns a process-cached immutable basis for truncation T (zero copy across seeks).
std::shared_ptr<const SpectralBasis> sharedSpectralBasis(int truncation);

// Forward spherical harmonic transform: grid (nLat × nLon) → triangular modes (re, im).
void toSpectral(const SpectralBasis& b, const std::vector<double>& grid,
                std::vector<double>& re, std::vector<double>& im, SpectralWorkspace* ws = nullptr);

// Inverse spherical harmonic transform: triangular modes (re, im) → grid (nLat × nLon).
void toGrid(const SpectralBasis& b, const std::vector<double>& re, const std::vector<double>& im,
            std::vector<double>& grid, SpectralWorkspace* ws = nullptr);

// Exact spectral curl wind u = -(1/R) ∂ψ/∂φ, v = +(1/(R cos φ)) ∂ψ/∂λ from streamfunction modes ψ_lm.
void windFromStream(const SpectralBasis& b, const std::vector<double>& psiRe, const std::vector<double>& psiIm,
                    std::vector<double>& eastWind, std::vector<double>& northWind, SpectralWorkspace* ws = nullptr);

// Exact spectral gradient u = +(1/(R cos φ)) ∂φ/∂λ, v = +(1/R) ∂φ/∂φ from scalar potential modes φ_lm.
void gradFromScalar(const SpectralBasis& b, const std::vector<double>& phiRe, const std::vector<double>& phiIm,
                    std::vector<double>& eastGrad, std::vector<double>& northGrad, SpectralWorkspace* ws = nullptr);

// Exact spectral radial vorticity ζ = r̂ · (∇ × u) from grid-space tangent vector (east, north).
void curlToSpectral(const SpectralBasis& b, std::span<const double> east, std::span<const double> north,
                    std::vector<double>& zetaRe, std::vector<double>& zetaIm, SpectralWorkspace* ws = nullptr);

// Extracts the divergence-free toroidal component r̂ × ∇ψ of a grid-space tangent vector field.
void helmholtzToroidal(const SpectralBasis& b, std::span<const double> east, std::span<const double> north,
                       std::vector<double>& toroidalEast, std::vector<double>& toroidalNorth,
                       SpectralWorkspace* ws = nullptr);

} // namespace derivean::spectral
