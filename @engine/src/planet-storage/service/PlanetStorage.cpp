#include "planet-storage/service/PlanetStorage.hpp"
#include "planet-archive/constant/ArchiveLimits.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"

namespace derivean::engine::planetStorage {
StorageCodec<planetRun::Snapshot> planetCodec() {
    return {planetArchive::maximumArchiveBytes, planetRestoration::encode, planetRestoration::decode};
}
} // namespace derivean::engine::planetStorage
