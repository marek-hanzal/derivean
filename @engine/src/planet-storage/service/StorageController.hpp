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

    using PathResolver =
        std::function<std::expected<std::filesystem::path, std::string>(const std::filesystem::path&, bool saving)>;

    StorageController(planetRun::RunController<Model>& run, StorageCodec<State> codec, PathResolver resolvePath = {});
    ~StorageController();

    StorageController(const StorageController&) = delete;
    StorageController& operator=(const StorageController&) = delete;

    [[nodiscard]] Receipt savePlanet(std::filesystem::path path);
    [[nodiscard]] Receipt loadPlanet(std::filesystem::path path);
    // The caller publishes completed loads between commands and frame preparation.
    void pump();
    [[nodiscard]] StorageStatus<State> read() const;

  private:
    [[nodiscard]] Receipt requestOperation(std::filesystem::path path, OperationKind kind);
    void work();
    void save(const StorageRequest<State>& accepted);
    void load(const StorageRequest<State>& accepted);
    void fail(std::string error);

    planetRun::RunController<Model>& run;
    StorageCodec<State> codec;
    PathResolver resolvePath;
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
