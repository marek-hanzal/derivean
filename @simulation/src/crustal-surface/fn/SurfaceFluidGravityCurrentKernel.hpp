#pragma once

#include "crustal-surface/fn/AdvanceSurfaceFluidGravityCurrent.hpp"
#include "crustal-surface/fn/SurfaceFluidTransportGeometry.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::crustalSurface {

// Per-neighbor outgoing edge discharge rate and monotone equilibrium capacity computed in Pass 1.
struct SurfaceFluidOutflowSlotState {
    double dischargeRateCubicMetersPerSecond = 0.0;
    double maximumEquilibriumVolumeCubicMeters = 0.0;
};

// Compact 32-byte per-cell donor state packed in Pass 2 so Pass 3 neighbor gathers fetch total outflow,
// inverse thickness, temperature, and source temperature from a single cache line.
struct SurfaceFluidDonorScalarState {
    double totalOutflowVolumeCubicMeters = 0.0;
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

struct SurfaceFluidOutflowChunkSummary {
    double minimumSubstepSeconds = 0.0;
    double maximumHeadDropMeters = 0.0;
    bool anyCellCanCoolOrAboveAmbient = false;
};

struct SurfaceFluidGatherChunkSummary {
    std::size_t mobileCellCount = 0U;
    double maximumMobileThicknessMeters = 0.0;
};

void computeDenseActiveHeadDropSumsRange(std::uint32_t beginCell, std::uint32_t endCell,
                                         const SurfaceFluidTransportGeometry& geometry,
                                         const SurfaceFluidTransportWorkspace& workspace, const std::uint8_t* isMobile,
                                         double* activeHeadDropOverAreaOut) noexcept;

void computeSparseActiveHeadDropSumsRange(std::span<const std::uint32_t> cellIndices,
                                          const SurfaceFluidTransportGeometry& geometry,
                                          const SurfaceFluidTransportWorkspace& workspace,
                                          const std::int32_t* cellOwnerComponent, std::int32_t ownerComponentIndex,
                                          double* activeHeadDropOverAreaOut) noexcept;

[[nodiscard]] SurfaceFluidOutflowChunkSummary evaluateDenseOutflowRange(
    std::uint32_t beginCell, std::uint32_t endCell, const SurfaceFluidTransportGeometry& geometry,
    const SurfaceFluidTransportWorkspace& workspace, const std::uint8_t* isMobile, const double* activeHeadDropOverArea,
    double remainingDurationSeconds, double significantCoolingThicknessFloor, double exposedCrustFraction,
    SurfaceFluidOutflowSlotState* cellSlotOutflowStates, double* outflowRates) noexcept;

[[nodiscard]] SurfaceFluidOutflowChunkSummary evaluateSparseOutflowRange(
    std::span<const std::uint32_t> cellIndices, const SurfaceFluidTransportGeometry& geometry,
    const SurfaceFluidTransportWorkspace& workspace, const double* activeHeadDropOverArea,
    double remainingDurationSeconds, double significantCoolingThicknessFloor, double exposedCrustFraction,
    SurfaceFluidOutflowSlotState* cellSlotOutflowStates, double* outflowRates) noexcept;

void computeDenseDonorScaleRange(std::uint32_t beginCell, std::uint32_t endCell,
                                 const SurfaceFluidTransportGeometry& geometry,
                                 const SurfaceFluidTransportWorkspace& workspace, const std::uint8_t* isMobile,
                                 const SurfaceFluidOutflowSlotState* cellSlotOutflowStates, const double* outflowRates,
                                 double substepSeconds, double* cellSlotTransferVolumesOut,
                                 SurfaceFluidDonorScalarState* donorScalarsOut) noexcept;

void computeSparseDonorScaleRange(std::span<const std::uint32_t> cellIndices,
                                  const SurfaceFluidTransportGeometry& geometry,
                                  const SurfaceFluidTransportWorkspace& workspace,
                                  const SurfaceFluidOutflowSlotState* cellSlotOutflowStates, const double* outflowRates,
                                  double substepSeconds, double* cellSlotTransferVolumesOut,
                                  SurfaceFluidDonorScalarState* donorScalarsOut) noexcept;

[[nodiscard]] SurfaceFluidGatherChunkSummary gatherAndCoolDenseRange(
    std::uint32_t beginCell, std::uint32_t endCell, const SurfaceFluidTransportGeometry& geometry,
    const SurfaceFluidTransportWorkspace& workspace, const std::uint8_t* isMobile,
    const double* cellSlotTransferVolumes, const SurfaceFluidDonorScalarState* donorScalars,
    double exposedCrustFraction, double substepSeconds, SurfaceFluidNextStateBuffers& nextBuffers,
    std::uint8_t* isActiveOut, std::uint8_t* isPendingMobileOut, double* pendingRemainingTimeSecondsOut);

[[nodiscard]] SurfaceFluidGatherChunkSummary gatherAndCoolSparseRange(
    std::span<const std::uint32_t> cellIndices, const SurfaceFluidTransportGeometry& geometry,
    const SurfaceFluidTransportWorkspace& workspace, const std::uint8_t* isMobile,
    const double* cellSlotTransferVolumes, const SurfaceFluidDonorScalarState* donorScalars,
    double exposedCrustFraction, double substepSeconds, SurfaceFluidNextStateBuffers& nextBuffers,
    std::uint8_t* isActiveOut, std::uint8_t* isPendingMobileOut, double* pendingRemainingTimeSecondsOut);

} // namespace derivean::simulation::crustalSurface
