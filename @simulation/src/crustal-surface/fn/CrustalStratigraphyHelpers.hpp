#pragma once

#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalSurface {

inline constexpr std::uint32_t maximumIndexedSpeciesKey = 32U;
inline constexpr double surfaceCapBurialTransferThresholdMeters = 2000.0;

// Compact dense lookup table indexed by species component key (< 32) for zero-branch inner loops.
struct SpeciesPropertyLookup {
    std::array<const thermodynamics::MaterialEquationOfState*, maximumIndexedSpeciesKey> equations{};
    std::array<double, maximumIndexedSpeciesKey> referenceDensitiesKilogramsPerCubicMeter{};
    std::uint8_t defaultMantleSpeciesKey = 0U;
    double defaultMantleDensityKilogramsPerCubicMeter = 3300.0;
};

struct SpeciesThicknessContribution {
    std::uint8_t speciesKey = 0U;
    double thicknessMeters = 0.0;
};

struct SurfaceLayerThermalProperties {
    double thermalEmissivity = 0.92;
    double volumetricHeatCapacityJoulesPerCubicMeterKelvin = 3.3e6;
};

[[nodiscard]] std::uint32_t computeCrustalSurfaceSubdivisionLevel(std::uint32_t mantleSubdivisionLevel) noexcept;

[[nodiscard]] SpeciesPropertyLookup buildSpeciesPropertyLookup(
    std::span<const thermodynamics::ComponentLaw> laws) noexcept;

[[nodiscard]] double speciesReferenceDensity(const SpeciesPropertyLookup& lookup, std::uint8_t speciesKey) noexcept;

// Conductive lithospheric geotherm base temperature bounded by the basement rock's Simon-Glatzel rheological lockup
// isotherm (Turcotte & Schubert 2014 Ch. 4; Solomatov 2000).
[[nodiscard]] double computeSolidLithosphereBaseTemperatureKelvin(const SpeciesPropertyLookup& lookup,
                                                                  double skinTemperatureKelvin,
                                                                  double mantleTemperatureKelvin,
                                                                  double mantleDensityKilogramsPerCubicMeter,
                                                                  double gravityMetersPerSecondSquared,
                                                                  double lithosphereThicknessMeters) noexcept;

// Returns true strictly from EOS properties when a refractory species stays positively buoyant relative to mantle
// without a high-pressure dense metamorphic polymorph (e.g. felsic continental crust; Cloos 1993; Rudnick & Gao 2003).
[[nodiscard]] bool isSpeciesBuoyantEndmember(const SpeciesPropertyLookup& lookup, std::uint8_t speciesKey,
                                             double ambientMantleDensityKilogramsPerCubicMeter) noexcept;

// Returns a species's high-pressure slab density [kg/m^3] strictly from EOS metamorphic product metadata (e.g. basalt
// -> eclogite at slab depth; Ito & Kennedy 1971; Cloos 1993), or its reference density if non-metamorphic.
[[nodiscard]] double speciesSubductedSlabDensityKilogramsPerCubicMeter(const SpeciesPropertyLookup& lookup,
                                                                       std::uint8_t speciesKey) noexcept;

// Sums the total crustal thickness [m] of chemically buoyant, non-subductable endmember rock in a cell across layers
// 1..3 (data-driven EOS measure of cratonic differentiation; Jordan 1978; Cloos 1993).
[[nodiscard]] double computeCellBuoyantDifferentiatedThicknessMeters(
    const CrustalSurfaceState& state, const SpeciesPropertyLookup& lookup, std::uint32_t cellIndex,
    double ambientMantleDensityKilogramsPerCubicMeter) noexcept;

[[nodiscard]] double computeLayerDensityKilogramsPerCubicMeter(const CrustalSurfaceState& state,
                                                               const SpeciesPropertyLookup& lookup,
                                                               std::uint32_t layerIndex,
                                                               std::uint32_t cellIndex) noexcept;

[[nodiscard]] double computeLayerDensityKilogramsPerCubicMeterWithSlot(
    const CrustalSurfaceState& state, const SpeciesPropertyLookup& lookup, std::uint32_t layerIndex,
    std::uint32_t cellIndex, std::uint32_t knownInventorySlot, bool useKnownSlot) noexcept;

// Resolves composition-weighted EOS thermal emissivity and volumetric heat capacity [J/(m^3*K)] for a layer cell.
[[nodiscard]] SurfaceLayerThermalProperties computeLayerThermalProperties(const CrustalSurfaceState& state,
                                                                          const SpeciesPropertyLookup& lookup,
                                                                          std::uint32_t layerIndex,
                                                                          std::uint32_t cellIndex) noexcept;

[[nodiscard]] SurfaceLayerThermalProperties computeLayerThermalPropertiesWithSlot(
    const CrustalSurfaceState& state, const SpeciesPropertyLookup& lookup, std::uint32_t layerIndex,
    std::uint32_t cellIndex, std::uint32_t knownInventorySlot, bool useKnownSlot) noexcept;

// Mixes an arbitrary list of incoming species thicknesses into a cell's stratigraphic layer in one order-independent
// double-precision pass, conserving every active species in layerMultiSpeciesInventories and synchronizing the cached
// top-2 display summary.
void mixLayerMultiSpeciesComposition(CrustalSurfaceState& state, std::uint32_t layerIndex, std::uint32_t cellIndex,
                                     double existingThicknessMeters,
                                     std::span<const SpeciesThicknessContribution> incomingContributions);

// Mixes an incoming volume of (incomingPrimary, incomingSecondary, incomingSecondaryFraction) into a cell's
// stratigraphic layer, preserving total thickness and full multi-species composition deterministically.
void mixLayerComposition(CrustalSurfaceState& state, std::uint32_t layerIndex, std::uint32_t cellIndex,
                         double existingThicknessMeters, double incomingThicknessMeters,
                         std::uint8_t incomingPrimaryKey, std::uint8_t incomingSecondaryKey,
                         double incomingSecondaryFraction);

// Uniformly compacts surfaceCap > surfaceCapBurialTransferThresholdMeters into the buoyancy-appropriate crustal layer
// across all cells regardless of fluid deposit presence, preserving total thickness, full multi-species composition,
// and Airy buoyancy. Returns true if any cell was compacted.
[[nodiscard]] bool compactSurfaceCapStratigraphy(const SpeciesPropertyLookup& lookup, CrustalSurfaceState& stateInOut,
                                                 core::WorkQueue* workQueue = nullptr);

// Computes Airy isostatic elevation for a single cell from its 3 crustal layers above mantle basement.
[[nodiscard]] double computeCellAiryElevationMeters(const CrustalSurfaceState& state,
                                                    const SpeciesPropertyLookup& lookup, std::uint32_t cellIndex,
                                                    double ambientMantleDensityKilogramsPerCubicMeter) noexcept;

// Unified authoritative crustal column thickness breakdown separating basal lower crust (subject to Airy basal return)
// from overlying upper crust, surface cap, and pending mobile surface fluid (unaffected by basal return and receiving
// newly erupted refractory volcanics). Shared across ProjectCrustalDamageToMorphology, AdvanceBuoyantMeltColumn,
// EvolveConvectionAndTectonics, and EvolveSurfaceFluidTransport.
struct CrustalColumnThicknessBreakdown {
    double lowerCrustThicknessMeters = 0.0;
    double upperAndSurfaceThicknessMeters = 0.0;
    double meanCrustDensityKilogramsPerCubicMeter = 0.0;

    [[nodiscard]] constexpr double totalThicknessMeters() const noexcept {
        return lowerCrustThicknessMeters + upperAndSurfaceThicknessMeters;
    }
};

// Computes a single cell's authoritative crustal column thickness breakdown (lowerCrust vs upperCrust + surfaceCap +
// pendingMobileFluid).
[[nodiscard]] CrustalColumnThicknessBreakdown computeCellCrustalColumnThicknessBreakdown(
    const CrustalSurfaceState& state, std::uint32_t cellIndex, double pendingMobileFluidThicknessMeters = 0.0) noexcept;

// Applies Airy basal crust return (strictly scaling lowerCrustLayerIndex) and cold-reference refractory volcanic
// emplacement (strictly adding onto upper/surface crust), guaranteeing exact multi-substep vs aggregate equivalence.
[[nodiscard]] constexpr CrustalColumnThicknessBreakdown applyVolcanicBasalReturnAndEmplacementToColumnThickness(
    const CrustalColumnThicknessBreakdown& initialThickness, double basalReturnFraction,
    double addedRefractoryThicknessMeters) noexcept {
    const double retentionFactor = std::clamp(1.0 - std::clamp(basalReturnFraction, 0.0, 1.0), 0.0, 1.0);
    return CrustalColumnThicknessBreakdown{
        .lowerCrustThicknessMeters = std::max(initialThickness.lowerCrustThicknessMeters, 0.0) * retentionFactor,
        .upperAndSurfaceThicknessMeters = std::max(initialThickness.upperAndSurfaceThicknessMeters, 0.0) +
                                          std::max(addedRefractoryThicknessMeters, 0.0),
    };
}

// Evaluates smooth thermal solidity [0, 1] of a cold crustal lid from solid lithosphere base and surface skin
// temperatures (shared across PopulateThinShellInputs and AdvectCrustalStratigraphy).
[[nodiscard]] constexpr double computeCrustalThermalSolidityFactor(double solidLithosphereBaseTemperatureKelvin,
                                                                   double surfaceSkinTemperatureKelvin) noexcept {
    return std::clamp((solidLithosphereBaseTemperatureKelvin - 250.0 - surfaceSkinTemperatureKelvin) / 400.0, 0.0, 1.0);
}

// Computes the non-thermal mechanical lithosphere thickness floor [m] (continental root shielding, cold surface chill
// floor, and minimum thin-shell thickness) shared symmetrically across pre- and post-advection time slices.
[[nodiscard]] constexpr double computeMechanicalLithosphereNonThermalFloorMeters(
    double crustalThicknessMeters, double buoyantDifferentiatedThicknessMeters, double cratonicKeelFactor,
    double crustalThermalSolidity, double localThermalKeelSurvival) noexcept {
    constexpr double minimumThinShellThicknessMeters = 1000.0;
    const double clampedSolidity = std::clamp(crustalThermalSolidity, 0.0, 1.0);
    const double clampedKeelFactor = std::clamp(cratonicKeelFactor, 0.0, 1.0);
    const double clampedSurvival = std::clamp(localThermalKeelSurvival, 0.0, 1.0);
    const double continentalRootShieldCeilingMeters = 32000.0 + 24000.0 * clampedSurvival;
    const double nonBuoyantCrustMeters =
        std::max(std::max(crustalThicknessMeters, 0.0) - std::max(buoyantDifferentiatedThicknessMeters, 0.0), 4000.0);
    const double protectedContinentalColumnMeters =
        std::max(buoyantDifferentiatedThicknessMeters, 0.0) + clampedKeelFactor * nonBuoyantCrustMeters;
    const double buoyantContinentalShieldThickness =
        clampedSolidity * std::min(protectedContinentalColumnMeters, continentalRootShieldCeilingMeters);
    const double coldSurfaceChillFloorMeters = 10000.0 * clampedSolidity;
    return std::max({buoyantContinentalShieldThickness, coldSurfaceChillFloorMeters, minimumThinShellThicknessMeters});
}

// Symmetrically composes effective mechanical lithosphere thickness [m] from thermal boundary-layer thickness,
// effective depleted harzburgite keel thickness, and the non-thermal floor so both thickening and thinning apply
// identically across PopulateThinShellInputs and AdvectCrustalStratigraphy.
[[nodiscard]] constexpr double composeEffectiveMechanicalLithosphereThicknessMeters(
    double thermalLithosphereBaseMeters, double effectiveKeelThicknessMeters,
    double minimumNonThermalFloorMeters) noexcept {
    constexpr double minimumThinShellThicknessMeters = 1000.0;
    const double thermalAndKeelMeters =
        std::max(thermalLithosphereBaseMeters, 0.0) + 0.5 * std::max(effectiveKeelThicknessMeters, 0.0);
    return std::max(
        {thermalAndKeelMeters, std::max(minimumNonThermalFloorMeters, 0.0), minimumThinShellThicknessMeters});
}

// Sums the total pre-basement crustal thickness [m] across layers 1..3 (lowerCrust + upperCrust + surfaceCap).
[[nodiscard]] double computeCellTotalCrustalThicknessMeters(const CrustalSurfaceState& state,
                                                            std::uint32_t cellIndex) noexcept;

// Continuous algebraic-semigroup brittle plastic-damage annealing from newly crystallized intact igneous crust
// emplacement across subduction arcs, lower-crustal anatexis, ridges, and surface volcanism (Bercovici & Ricard
// 2014): H_load = max(mechanicalLithosphereThicknessMeters, 1000 m), D_new = D * H_load / (H_load + max(added, 0)).
[[nodiscard]] double annealDamageFromNewIntactCrustalEmplacement(double currentDamage,
                                                                 double mechanicalLithosphereThicknessMeters,
                                                                 double addedIntactThicknessMeters) noexcept;

// Computes excess negative buoyancy mass per unit area [kg/m^2] from any stratigraphic layer denser than mantle.
[[nodiscard]] double computeCellNegativeBuoyancyMassPerSquareMeter(
    const CrustalSurfaceState& state, const SpeciesPropertyLookup& lookup, std::uint32_t cellIndex,
    double ambientMantleDensityKilogramsPerCubicMeter) noexcept;

} // namespace derivean::simulation::crustalSurface
