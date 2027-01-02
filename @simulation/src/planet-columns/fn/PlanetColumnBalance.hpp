#pragma once

#include "matter/schema/SurfaceReference.hpp"
#include "planet-columns/schema/PlanetColumnBalance.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <expected>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::planetColumns {

[[nodiscard]] PlanetColumnBalance computePlanetColumnBalance(const PlanetColumns& columns,
                                                             core::WorkQueue* workQueue = nullptr);

[[nodiscard]] world::SurfaceReference computeSurfaceReference(const PlanetColumns& columns,
                                                              core::WorkQueue* workQueue = nullptr) noexcept;

[[nodiscard]] std::expected<void, std::string> validatePlanetColumnsState(const PlanetColumns& columns,
                                                                          core::WorkQueue* workQueue = nullptr);

[[nodiscard]] std::expected<PlanetColumnBalance, std::string> validateAndComputePlanetColumnBalance(
    const PlanetColumns& columns, core::WorkQueue* workQueue = nullptr);

[[nodiscard]] std::expected<void, std::string> verifyPlanetColumnBalancePair(const PlanetColumnBalance& beforeBalance,
                                                                             const PlanetColumnBalance& afterBalance,
                                                                             const PlanetColumns& after,
                                                                             double stepDurationSeconds = 0.0);

[[nodiscard]] std::expected<void, std::string> verifyPlanetColumnStepFromBalance(
    const PlanetColumnBalance& beforeBalance, const PlanetColumns& after, core::WorkQueue* workQueue = nullptr,
    PlanetColumnBalance* outAfterBalance = nullptr, double stepDurationSeconds = 0.0);

[[nodiscard]] std::expected<void, std::string> verifyPlanetColumnStep(const PlanetColumns& before,
                                                                      const PlanetColumns& after,
                                                                      core::WorkQueue* workQueue = nullptr,
                                                                      PlanetColumnBalance* outAfterBalance = nullptr,
                                                                      double stepDurationSeconds = 0.0);

} // namespace derivean::simulation::planetColumns
