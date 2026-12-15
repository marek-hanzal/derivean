#pragma once
#include "terrain-detail/fn/BuildCoverage.hpp"
#include "terrain-detail/fn/SelectDetail.hpp"
#include "terrain-stream/schema/TerrainStatus.hpp"
#include <functional>

namespace derivean::engine::terrainStream {
class TerrainStream final {
  public:
    using Snapshot = std::shared_ptr<const planetRun::Snapshot>;
    using CoverageBuilder = std::function<decltype(terrainDetail::buildCoverage)>;
    using DetailSelector = std::function<decltype(terrainDetail::selectDetail)>;

    explicit TerrainStream(CoverageBuilder build = terrainDetail::buildCoverage,
                           DetailSelector select = terrainDetail::selectDetail);
    ~TerrainStream();

    // Pump once per confirmed snapshot or camera change. Polling an unchanged pair is idempotent.
    [[nodiscard]] std::expected<void, std::string> request(Snapshot snapshot, const camera::FlightView& view);
    [[nodiscard]] TerrainStatus read() const;
    // Drop abandoned poses without interrupting an admitted revision at the restored eye.
    void retainPose(const camera::FlightView& view);
    void reset();

  private:
    struct State;
    std::unique_ptr<State> state;
};
} // namespace derivean::engine::terrainStream
