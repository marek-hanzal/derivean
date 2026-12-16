#pragma once
#include "planet-run/service/RunController.hpp"
#include "planet-storage/schema/PreparedLoad.hpp"
#include "planet-storage/schema/StorageCodec.hpp"
#include "planet-storage/schema/StorageRequest.hpp"
#include "planet-storage/schema/StorageStatus.hpp"

namespace derivean::engine::planetStorage {
// Keep the run alive until after this worker joins.
template <class Model> class StorageController final {
  public:
    using State = typename Model::Snapshot;
    using Receipt = std::expected<std::uint64_t, std::string>;

    StorageController(planetRun::RunController<Model>& run, StorageCodec<State> codec);
    ~StorageController();

    StorageController(const StorageController&) = delete;
    StorageController& operator=(const StorageController&) = delete;

    [[nodiscard]] Receipt savePlanet(std::filesystem::path path, std::optional<SidecarPayload> sidecar = std::nullopt);
    [[nodiscard]] Receipt loadPlanet(std::filesystem::path path);
    // The caller publishes completed loads between commands and frame preparation.
    void pump();
    [[nodiscard]] StorageStatus<State> read() const;

  private:
    [[nodiscard]] Receipt requestOperation(std::filesystem::path path, OperationKind kind,
                                           std::optional<SidecarPayload> sidecar = std::nullopt);
    void work();
    [[nodiscard]] std::expected<std::size_t, std::string> save(const planetRun::RunStatus<State>& status,
                                                               planetFile::PlanetFileReservation reservation,
                                                               const std::optional<SidecarPayload>& sidecar);
    void load(const StorageRequest<State>& accepted);
    void fail(std::string error);

    planetRun::RunController<Model>& run;
    StorageCodec<State> codec;
    mutable std::mutex mutex;
    std::condition_variable changed;
    std::optional<Operation> operation;
    std::optional<StorageRequest<State>> request;
    std::optional<PreparedLoad<State>> prepared;
    bool closing = false;
    std::jthread worker;
};
} // namespace derivean::engine::planetStorage

#include "planet-storage/service/StorageWorker.hpp"
