#include "planet-storage/service/PlanetStorage.hpp"
#include "planet-archive/constant/ArchiveLimits.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"

namespace derivean::engine::planetStorage {
StorageCodec<planetRun::Snapshot> planetCodec() {
    return {planetArchive::maximumArchiveBytes, planetRestoration::encode,
            [](std::span<const std::byte> bytes, std::uint64_t firstAvailableIdentity) {
                return planetRestoration::decode(bytes, firstAvailableIdentity);
            }};
}
} // namespace derivean::engine::planetStorage
