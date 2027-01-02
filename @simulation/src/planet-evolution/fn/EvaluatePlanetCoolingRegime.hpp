#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-evolution/schema/CrustCoolingTimescales.hpp"
#include "planet-evolution/schema/ZeroCompetenceMoltenStatus.hpp"
#include "sample-time/schema/ExactSeconds.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <cstdint>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::planetEvolution::detail {

struct PlanetCoolingRegimeSummary {
    CrustCoolingTimescales coolingTimescales{};
    ZeroCompetenceMoltenStatus moltenStatus{};
    bool hasActiveFluidLid = false;
    bool requiresThinLidSubwindowing = false;
    bool hasActiveAtmospherePath = false;
};

inline constexpr double thinLithosphereSubwindowThresholdSeconds = 1.0e3 * chronology::secondsPerJulianYear;
inline constexpr std::int64_t activeFluidLidScanWindowWholeSeconds = 100LL * chronology::secondsPerJulianYear;
inline constexpr double initialThinLithosphereSubwindowSeconds = 2.0e3 * chronology::secondsPerJulianYear;
inline constexpr double thinLithosphereSubwindowGrowthRatio = 1.5;
inline constexpr double zeroCompetenceHighMeltThreshold = 0.75;
inline constexpr double zeroCompetenceSafetyMeltThreshold = 0.55;
inline constexpr double hotSilicateRockRainTemperatureThresholdKelvin = 2000.0;
inline constexpr double hotSilicateRockRainPressureThresholdPascals = 100.0;
inline constexpr double maximumCoupledPhysicalStepSeconds = 5.0e6 * chronology::secondsPerJulianYear;
inline constexpr double maximumRapidAtmosphereCoupledStepSeconds = 1.0e6 * chronology::secondsPerJulianYear;

// Fused parallel deterministic chunked scan replacing 5 separate serial full-planet cooling-regime passes.
[[nodiscard]] PlanetCoolingRegimeSummary evaluatePlanetCoolingRegimeSummary(const planetColumns::PlanetColumns& columns,
                                                                            core::WorkQueue* workQueue = nullptr);

[[nodiscard]] CrustCoolingTimescales estimateCrustCoolingTimescales(const planetColumns::PlanetColumns& columns,
                                                                    core::WorkQueue* workQueue = nullptr);

[[nodiscard]] ZeroCompetenceMoltenStatus inspectZeroCompetenceMagmaOcean(const planetColumns::PlanetColumns& columns);

[[nodiscard]] bool hasActiveFluidLidSolidification(const planetColumns::PlanetColumns& columns) noexcept;

[[nodiscard]] bool requiresThinLithosphereSubwindowing(const planetColumns::PlanetColumns& columns) noexcept;

[[nodiscard]] bool hasActiveAtmospherePath(const planetColumns::PlanetColumns& columns) noexcept;

[[nodiscard]] time::ExactSeconds computeNextCoupledSubstepEndFromSummary(
    const planetColumns::PlanetColumns& columns, const PlanetCoolingRegimeSummary& regimeSummary,
    const time::ExactSeconds& substepCursor, const time::ExactSeconds& intervalEnd) noexcept;

[[nodiscard]] time::ExactSeconds computeNextCoupledSubstepEnd(const planetColumns::PlanetColumns& columns,
                                                              const time::ExactSeconds& substepCursor,
                                                              const time::ExactSeconds& intervalEnd,
                                                              bool atmospherePathActiveAtStart) noexcept;

[[nodiscard]] bool shouldUseSubwindowedThermalBolidePathFromSummary(
    const planetColumns::PlanetColumns& columns, const PlanetCoolingRegimeSummary& regimeSummary,
    const time::PhysicalInterval& substepInterval) noexcept;

[[nodiscard]] bool shouldUseSubwindowedThermalBolidePath(const planetColumns::PlanetColumns& columns,
                                                         const time::PhysicalInterval& substepInterval,
                                                         bool atmospherePathActiveAtStart) noexcept;

} // namespace derivean::simulation::planetEvolution::detail
