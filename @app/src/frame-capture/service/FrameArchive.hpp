#pragma once
#include "frame-capture/service/PresentedFrame.hpp"

#include <nlohmann/json.hpp>
#include <deque>
#include <filesystem>
#include <future>

namespace derivean::application {

// One write at a time. Paths are immutable until evicted or the instance exits.
class FrameArchive {
  public:
    ~FrameArchive();
    [[nodiscard]] nlohmann::json save(const PresentedFrame& frame, const std::filesystem::path& directory);
    [[nodiscard]] std::optional<bool> finish();

  private:
    std::uint64_t sequence = 0;
    std::deque<std::filesystem::path> files;
    std::future<bool> writing;
};

} // namespace derivean::application
