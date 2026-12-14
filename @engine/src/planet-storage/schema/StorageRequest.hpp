#pragma once
#include "planet-file/service/PlanetFileReservation.hpp"
#include "planet-run/schema/RunStatus.hpp"

namespace derivean::engine::planetStorage {
template <class State> struct StorageRequest {
    struct Save {
        planetFile::PlanetFileReservation reservation;
        planetRun::RunStatus<State> status;
    };

    std::filesystem::path path;
    std::uint64_t runIdentity;
    std::optional<Save> saved;
};
} // namespace derivean::engine::planetStorage
