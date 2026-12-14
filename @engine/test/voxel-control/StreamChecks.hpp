#pragma once

#include "calculation-acceptance/Expect.hpp"
#include "voxel-stream/service/RegionStream.hpp"
#include <chrono>
#include <thread>

namespace derivean::engine::test::voxelControl {
inline voxelStream::RegionStream::FrameHandle readyFrame(const voxelStream::RegionStream& stream,
                                                         const voxelStream::Source& source, std::uint64_t selection) {
    using namespace std::chrono_literals;
    using Clock = std::chrono::steady_clock;
    const auto deadline = Clock::now() + 30s;
    for (;;) {
        const auto frame = stream.read();
        require(frame && frame->source == source && frame->selection == selection,
                "the stream published a stale source or selection");
        require(frame->error.empty(), frame->error);
        if (frame->collision) {
            return frame;
        }
        require(Clock::now() < deadline,
                std::format("run {}, revision {}, selection {} | timed out with {}/{} regions ready",
                            source.revision.runIdentity, source.revision.revision, selection,
                            frame->metrics.readyRegionCount, frame->regions.size()));
        std::this_thread::sleep_for(1ms);
    }
}
} // namespace derivean::engine::test::voxelControl
