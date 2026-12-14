#pragma once
#include "local-matter/fn/ReadLocalMatter.hpp"
#include <initializer_list>

namespace derivean::engine::test::spatialAccuracy {
world::LocalMatter preparePlanetVolume(const world::MatterView& matter, world::SpaceBox region, const char* name);
void checkPlanetVolume(const world::MatterView& matter, const world::LocalMatter& local, world::SpaceBox box,
                       double edgeMeters, std::initializer_list<std::uint32_t> owners, const char* name);
} // namespace derivean::engine::test::spatialAccuracy
