#pragma once
#include "planet-run/service/PlanetRun.hpp"
#include "planet-storage/service/StorageController.hpp"

namespace derivean::engine::planetStorage {
using PlanetStorage = StorageController<planetRun::PlanetModel>;
[[nodiscard]] StorageCodec<planetRun::Snapshot> planetCodec();
} // namespace derivean::engine::planetStorage
