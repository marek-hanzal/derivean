#pragma once

#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>

namespace derivean::simulation::crustalImpacts {

// Purely continuous physical inputs coupling crustal impact bombardment, retention, advection, burial, and relaxation.
struct CrustalImpactEvolutionInputs {
    double planetRadiusMeters = 6.371e6;
    double stepDurationSeconds = 0.0;
    std::span<const float> surfaceSkinTemperatureKelvin;
    std::span<const double> structuralCrustSolidusTemperatureKelvin;
    std::span<const double> surfaceGravityMetersPerSecondSquared;
    std::span<const float> plateVelocityEastMetersPerSecond;
    std::span<const float> plateVelocityNorthMetersPerSecond;
    std::span<const float> strainRateInvariantPerSecond;
    std::span<const float> plasticDamage;
    std::span<const float> stepDepositedSurfaceFluidThicknessMeters;
};

struct CrustalImpactEvolutionSummary {
    std::uint32_t newlyFormedMacroCraterCount = 0U;
    std::uint32_t survivingMacroCraterCount = 0U;
    double stepSolidCrustAreaFraction = 0.0;
    double meanImpactFluencePerSquareKilometer = 0.0;
};

// Derives a deterministic non-zero bombardment seed strictly from committed initial MaterialFields state.
[[nodiscard]] std::uint64_t deriveDeterministicBombardmentSeed(const world::MaterialFields& fields) noexcept;

// Initializes a clean zero-crater catalog at planetary t = 0 with deterministic bombardment seed.
[[nodiscard]] ImpactCraterCatalog initializeImpactCraterCatalog(const world::MaterialFields& fields,
                                                                std::uint32_t surfaceCellCount);

// Advances authoritative impact bombardment over [elapsed, elapsed + stepDurationSeconds]:
// - Advects existing macro craters with local plate velocity, accumulates volcanic burial fill, degrades with
//   tectonic strain, and erases craters remelted above local structural solidus.
// - Emits new deterministic Neukum-Marchi macro basins (4-300 km) strictly on solidified crust (T_skin < T_solidus).
// - Updates per-cell solid-crust mesoscale bombardment fluence, burial ceiling/depth, and tectonic degradation.
[[nodiscard]] CrustalImpactEvolutionSummary evolveCrustalImpacts(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const CrustalImpactEvolutionInputs& inputs,
    ImpactCraterCatalog& catalogInOut);

} // namespace derivean::simulation::crustalImpacts
