#pragma once
#include "voxel-stream/schema/Frame.hpp"
#include <expected>
#include <functional>
#include <span>
#include <stop_token>

namespace derivean::engine::voxelStream {
// The stream owns one worker. Requests and reads run on the desktop/control thread.
class RegionStream final {
  public:
    using Builder = std::function<std::expected<RegionProduct, std::string>(const Source&, RegionCoordinate,
                                                                           std::stop_token)>;
    using FrameHandle = std::shared_ptr<const Frame>;

    RegionStream();
    explicit RegionStream(Builder builder);
    ~RegionStream();

    // Coordinates are unique and ordered by increasing priority. An identical request is a no-op.
    [[nodiscard]] std::expected<void, std::string> request(Source source, std::uint64_t selection,
                                                          std::span<const RegionCoordinate> regions);
    [[nodiscard]] FrameHandle read() const;

    // Drop queued and in-flight work, retaining completed products for a return to this snapshot.
    void deactivate();
    // In addition, release the snapshot and cache after replacing the run.
    void reset();

  private:
    struct State;
    std::unique_ptr<State> state;
};
} // namespace derivean::engine::voxelStream
