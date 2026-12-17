#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "seismic-mechanics/fn/EvaluateCrustalElasticProperties.hpp"
#include "seismic-mechanics/schema/SeismicWaveEvent.hpp"
#include "surface-bolides/schema/ExactBolideTimestamp.hpp"
#include "surface-bolides/schema/UpcomingBolideForecast.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::seismicMechanics {

// Kanamori (1977) moment magnitude Mw = (2/3) * (log10(M0) - 9.1).
[[nodiscard]] double computeKanamoriMomentMagnitude(double seismicMomentNewtonMeters) noexcept;

// Inverse Kanamori (1977) seismic moment M0 = 10^(1.5 * Mw + 9.1) [N*m].
[[nodiscard]] double computeSeismicMomentFromMagnitude(double momentMagnitude) noexcept;

// Kostrov (1974) seismic moment release rate [N*m/s] for one crustal cell: 2 * mu * V * eps_dot * brittleCoupling.
[[nodiscard]] double computeKostrovCellMomentRateNewtonMetersPerSecond(double shearModulusPascals,
                                                                       double cellAreaSquareMeters,
                                                                       double seismogenicThicknessMeters,
                                                                       double strainRateInvariantPerSecond,
                                                                       double plasticDamage) noexcept;

// Exact analytical expected seismic moment E[M_0] [N*m] for truncated Gutenberg-Richter sampling
// M_w = M_min - log10(max(u, u_min)) / b with u ~ Uniform(0, 1), including the upper-tail truncation point mass.
[[nodiscard]] double computeTruncatedGutenbergRichterMeanMomentNewtonMeters(
    double minimumMomentMagnitude, double minimumUniformTailProbability,
    double gutenbergRichterSlopeValue = 1.0) noexcept;

// Builds an authoritative physical seismic wave source from a live bolide impact using empirical
// seismic coupling efficiency eta_seismic = 1e-4 (Teanby & Wookey 2011) and local EOS elastic speeds.
[[nodiscard]] SeismicWaveEvent buildSeismicWaveFromBolideImpact(const surfaceBolides::UpcomingBolideForecast& forecast,
                                                                const LocalCrustalElasticProperties& elasticProperties,
                                                                double planetRadiusMeters,
                                                                double surfaceGravityMetersPerSecondSquared) noexcept;

// Builds an explicit physical tectonic fault rupture event at epicenterDirectionUnit with moment magnitude Mw
// and local EOS elastic wave speeds (used by deterministic tectonic generator and controlled physical tests).
[[nodiscard]] SeismicWaveEvent buildTectonicSeismicWaveEvent(
    std::uint64_t eventIdentifier, const surfaceBolides::ExactBolideTimestamp& originTimestamp,
    const glm::dvec3& epicenterDirectionUnit, const glm::dvec3& strikeAxisUnit, double momentMagnitude,
    double hypocenterDepthMeters, const LocalCrustalElasticProperties& elasticProperties,
    double planetRadiusMeters) noexcept;

// Deterministically schedules tectonic earthquakes inside [windowStart, windowEnd) within the observer's 250 km
// seismic horizon strictly from authoritative L_surface strainRate, plasticDamage, and EOS shear modulus mu.
// Strictly dt-invariant across arbitrary substep partitions via fixed 60 s time buckets.
[[nodiscard]] std::vector<SeismicWaveEvent> generateTectonicSeismicEventsInInterval(
    std::uint64_t planetSeed, const surfaceBolides::ExactBolideTimestamp& windowStart,
    const surfaceBolides::ExactBolideTimestamp& windowEnd, const planetRun::Snapshot* snapshot,
    const surfaceExplorer::SurfaceRelief* relief, const glm::dvec3& observerDirectionUnit, double planetRadiusMeters);

} // namespace derivean::engine::seismicMechanics
