#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::history {
class CausalHistoryLedger;
} // namespace derivean::simulation::history

namespace derivean::simulation::crustalImpacts {

// Purely continuous physical inputs coupling absolute-time bolide flux, Pi-group cratering, mass/energy accretion,
// giant-impact lithospheric cracking, material-bound advection, continuous burial, and super-solidus remelting.
struct CrustalImpactEvolutionInputs {
    double planetRadiusMeters = 6.371e6;
    double stepDurationSeconds = 0.0;
    double escapeVelocityMetersPerSecond = 0.0;
    BolideSpeciesCatalog bolideSpeciesCatalog{};
    std::span<const float> surfaceSkinTemperatureKelvin;
    std::span<const double> structuralCrustSolidusTemperatureKelvin;
    std::span<const double> structuralCrustLiquidusTemperatureKelvin;
    std::span<const double> surfaceGravityMetersPerSecondSquared;
    std::span<const double> targetRockDensityKilogramsPerCubicMeter;
    std::span<const double> targetSpecificHeatJoulesPerKilogramKelvin;
    std::span<const double> targetLatentHeatJoulesPerKilogram;
    std::span<const double> targetCohesionPascals;
    // Depth-averaged intact lithospheric Byerlee/ductile yield stress [Pa] governing through-lithosphere shock damage
    // (Melosh 1989); falls back to targetCohesionPascals only when omitted by synthetic callers.
    std::span<const double> lithosphereYieldStressPascals{};
    std::span<const double> lithosphereThicknessMeters;
    std::span<const double> surfaceFluidMobilityFactors;
    std::span<const float> plateVelocityEastMetersPerSecond;
    std::span<const float> plateVelocityNorthMetersPerSecond;
    std::span<const float> strainRateInvariantPerSecond;
    std::span<const float> plasticDamage;
    std::span<const float> stepDepositedSurfaceFluidThicknessMeters;
    // Optional per-cell tectonic resurfacing erasure signals in [0, 1] from active subduction and ridge spreading.
    std::span<const float> stepSubductedCrustFraction{};
    std::span<const float> stepSeafloorCreationFraction{};
    // Optional explicit physical bolide injections (empty in normal evolution; supports deterministic controlled
    // tests).
    std::span<const PhysicalBolideImpactEvent> explicitInjectedBolides;
    bool enableBackgroundBolideFlux = true;
    std::uint32_t maximumMacroCraterRetentionCount = defaultMaximumTechnicalMacroCraterCount;
    double bakedResolutionDiameterFactor = defaultBakedResolutionDiameterFactor;
    history::CausalHistoryLedger* historyLedger = nullptr;
    std::uint64_t historyRunIdentifier = 0U;
    std::uint64_t historyPublishSequence = 0U;
};

struct CrustalImpactEvolutionSummary {
    std::uint32_t newlyFormedMacroCraterCount = 0U;
    std::uint32_t newlyBakedBasinCount = 0U;
    std::uint32_t evictedAndBakedMacroCraterCount = 0U;
    std::uint32_t survivingMacroCraterCount = 0U;
    std::uint32_t stepBolideCount = 0U;
    double stepImpactorAccretedMassKilograms = 0.0;
    double stepImpactorDeliveredKineticEnergyJoules = 0.0;
    double stepImpactMeltVolumeCubicMeters = 0.0;
    double stepSolidCrustAreaFraction = 0.0;
    double meanImpactFluencePerSquareKilometer = 0.0;
};

// Derives a deterministic non-zero bombardment seed strictly from committed initial MaterialFields state.
[[nodiscard]] std::uint64_t deriveDeterministicBombardmentSeed(const world::MaterialFields& fields) noexcept;

// Initializes a clean zero-crater catalog at planetary t = 0 with deterministic bombardment seed and Lagrangian
// origins.
[[nodiscard]] ImpactCraterCatalog initializeImpactCraterCatalog(
    const world::MaterialFields& fields, const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid);

// Advances authoritative physical bolide bombardment and material-bound impact history over [elapsed, elapsed + dt):
// - Advects Lagrangian material origins, surface remelt generations, baked relief, and explicit macro craters.
// - Applies continuous monotonic burial ramps (zero 150 m cliff) and dt-invariant remelt generation bumps.
// - Enumerates absolute-time dt-invariant physical bolides, accounts for accreted mass & kinetic energy on BOTH solid
//   crust and molten oceans, scales craters via Holsapple/Collins Pi-groups, bakes resolved basins (>= 2x cell spacing)
//   and any evicted macro craters directly into the L_surface grid, and emits O'Neill radial/annular cracking feedback.
[[nodiscard]] CrustalImpactEvolutionSummary evolveCrustalImpacts(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const CrustalImpactEvolutionInputs& inputs,
    ImpactCraterCatalog& catalogInOut, CrustalImpactSurfaceFeedback* surfaceFeedbackOut = nullptr,
    core::WorkQueue* workQueue = nullptr);

// Resolves a currently surviving macro crater strictly by its unique causal historyEventIdentifier (never by mutable
// compacted vector slot). Returns nullptr if the crater was baked directly, overprinted, retired, or evicted.
[[nodiscard]] const ImpactCraterRecord* findSurvivingMacroCraterByEventIdentifier(
    const ImpactCraterCatalog& catalog, std::uint64_t historyEventIdentifier) noexcept;

// Resolves the immutable birth description of a retained macro crater by its unique causal historyEventIdentifier.
[[nodiscard]] const ImpactCraterRecord* findCraterBirthRecordByEventIdentifier(
    const ImpactCraterCatalog& catalog, std::uint64_t historyEventIdentifier) noexcept;

// Resolves the immutable birth description of a retained macro crater by HistoryEventRecord::payloadChannelIndex.
// Returns nullptr when payloadChannelIndex is history::invalidHistoryPayloadIndex (baked directly) or out of bounds.
[[nodiscard]] const ImpactCraterRecord* findCraterBirthRecordByPayloadIndex(const ImpactCraterCatalog& catalog,
                                                                            std::uint64_t payloadChannelIndex) noexcept;

} // namespace derivean::simulation::crustalImpacts
