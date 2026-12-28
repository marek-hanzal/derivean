#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "planetary-autopsy/PlanetaryAutopsyTypes.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <filesystem>

namespace derivean::engine::test::planetaryAutopsy {

// Exports global pure-monochrome bedrock hillshade, oceanic crustal age, tectonic boundaries/stress, and a high-detail
// regional monochrome hillshade centered on the strongest mountain/volcanic province.
[[nodiscard]] bool exportPlanetaryAutopsyMaps(const simulation::planetColumns::PlanetColumns& columns,
                                              const surfaceExplorer::PlanetarySurfaceRelief& relief,
                                              const SeedAutopsyReport& report,
                                              const std::filesystem::path& outputDirectory, core::WorkQueue* workQueue);

namespace detail {

[[nodiscard]] bool exportRegionalZoomHillshadeMap(const surfaceExplorer::PlanetarySurfaceRelief& relief,
                                                  const SeedAutopsyReport& report, double planetRadiusMeters,
                                                  const std::filesystem::path& outputDirectory,
                                                  core::WorkQueue* workQueue);

} // namespace detail

} // namespace derivean::engine::test::planetaryAutopsy
