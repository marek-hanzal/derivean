#pragma once
#include "planet-file/service/PlanetFileReservation.hpp"
#include "planet-run/schema/RunStatus.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <optional>
#include <vector>

namespace derivean::engine::planetStorage {

struct SidecarPayload {
    std::filesystem::path path{};
    std::vector<std::byte> bytes{};
    std::array<std::uint8_t, 32U> digestSha256{};
    std::uint64_t expectedMatterRevision = 0U;
};

template <class State> struct StorageRequest {
    struct Save {
        planetFile::PlanetFileReservation reservation;
        planetRun::RunStatus<State> status;
        std::optional<SidecarPayload> sidecar;
    };

    std::filesystem::path path;
    std::uint64_t runIdentity;
    std::optional<Save> saved;
};

} // namespace derivean::engine::planetStorage
