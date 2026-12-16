#pragma once

#include "crustal-surface/fn/AdvanceSurfaceFluidGravityCurrent.hpp"
#include "crustal-surface/fn/SurfaceFluidTransportGeometry.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::crustalSurface {

// Compact 32-byte per-cell donor state packed in Pass 2 so Pass 3 neighbor gathers fetch scale factor,
// inverse thickness, temperature, and source temperature from a single cache line.
struct SurfaceFluidDonorScalarState {
    double scaledSubstepFactor = 0.0;
    double inverseThicknessPerMeter = 0.0;
    double temperatureKelvin = 0.0;
    double sourceTemperatureKelvin = 0.0;
};

struct SurfaceFluidNextStateBuffers {
    std::vector<double> thicknessMeters;
    std::vector<double> freeSurfaceMeters;
    std::vector<double> temperatureKelvin;
    std::vector<double> sourceTemperatureKelvin;
    std::vector<SurfaceFluidRheologyParameters> cellRheology;
    std::vector<double> speciesThicknessMeters;
    std::vector<std::uint8_t> isMobile;
};

struct SurfaceFluidGatherChunkSummary {
    std::size_t mobileCellCount = 0U;
    double maximumMobileThicknessMeters = 0.0;
};

[[nodiscard]] double evaluateDenseOutflowRange(std::uint32_t beginCell, std::uint32_t endCell,
                                               const SurfaceFluidTransportGeometry& geometry,
                                               const SurfaceFluidTransportWorkspace& workspace,
                                               const std::uint8_t* isMobile, double remainingDurationSeconds,
                                               double significantCoolingThicknessFloor, double exposedCrustFraction,
                                               double* cellSlotOutflowRates, double* outflowRates) noexcept;

[[nodiscard]] double evaluateSparseOutflowRange(std::span<const std::uint32_t> cellIndices,
                                                const SurfaceFluidTransportGeometry& geometry,
                                                const SurfaceFluidTransportWorkspace& workspace,
                                                double remainingDurationSeconds,
                                                double significantCoolingThicknessFloor, double exposedCrustFraction,
                                                double* cellSlotOutflowRates, double* outflowRates) noexcept;

void computeDenseDonorScaleRange(std::uint32_t beginCell, std::uint32_t endCell,
                                 const SurfaceFluidTransportGeometry& geometry,
                                 const SurfaceFluidTransportWorkspace& workspace, const std::uint8_t* isMobile,
                                 const double* outflowRates, double substepSeconds,
                                 SurfaceFluidDonorScalarState* donorScalarsOut) noexcept;

void computeSparseDonorScaleRange(std::span<const std::uint32_t> cellIndices,
                                  const SurfaceFluidTransportGeometry& geometry,
                                  const SurfaceFluidTransportWorkspace& workspace, const double* outflowRates,
                                  double substepSeconds, SurfaceFluidDonorScalarState* donorScalarsOut) noexcept;

[[nodiscard]] SurfaceFluidGatherChunkSummary gatherAndCoolDenseRange(
    std::uint32_t beginCell, std::uint32_t endCell, const SurfaceFluidTransportGeometry& geometry,
    const SurfaceFluidTransportWorkspace& workspace, const std::uint8_t* isMobile, const double* cellSlotOutflowRates,
    const SurfaceFluidDonorScalarState* donorScalars, double exposedCrustFraction, double substepSeconds,
    SurfaceFluidNextStateBuffers& nextBuffers, std::uint8_t* isActiveOut);

[[nodiscard]] SurfaceFluidGatherChunkSummary gatherAndCoolSparseRange(
    std::span<const std::uint32_t> cellIndices, const SurfaceFluidTransportGeometry& geometry,
    const SurfaceFluidTransportWorkspace& workspace, const std::uint8_t* isMobile, const double* cellSlotOutflowRates,
    const SurfaceFluidDonorScalarState* donorScalars, double exposedCrustFraction, double substepSeconds,
    SurfaceFluidNextStateBuffers& nextBuffers, std::uint8_t* isActiveOut);

} // namespace derivean::simulation::crustalSurface
