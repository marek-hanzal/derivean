#include "frame-capture/service/FrameArchive.hpp"

#include "planet-view-mcp/fn/PlanetViewMcp.hpp"
#include <chrono>
#include <cstdio>
#include <string>

namespace derivean::application {
namespace {

std::string encodePath(const std::filesystem::path& path) {
    const auto encoded = path.u8string();
    return {encoded.begin(), encoded.end()};
}

bool removeImage(const std::filesystem::path& path) {
    std::error_code error;
    std::filesystem::remove(path, error);
    if (error) {
        std::fprintf(stderr, "[capture] Cannot remove frame (%d).\n", error.value());
    }
    return !error;
}

bool storeImage(const std::filesystem::path& path, PresentedFrame::Surface surface) {
    auto temporary = path;
    temporary += ".part";
    std::error_code error;
    if (SDL_SavePNG(surface.get(), encodePath(temporary).c_str())) {
        std::filesystem::rename(temporary, path, error);
        if (!error) {
            return true;
        }
    }
    removeImage(temporary);
    return false;
}

} // namespace

FrameArchive::~FrameArchive() {
    if (writing.valid()) {
        writing.wait();
    }
    for (const auto& file : files) {
        removeImage(file);
    }
}

nlohmann::json FrameArchive::save(const PresentedFrame& frame, const std::filesystem::path& directory) try {
    constexpr std::size_t retainedFrames = 8;
    if (writing.valid() || !frame.identity()) {
        return nullptr;
    }
    auto surface = frame.download();
    if (!surface) {
        return nullptr;
    }
    if (files.size() >= retainedFrames) {
        if (!removeImage(files.front())) {
            return nullptr;
        }
        files.pop_front();
    }
    const auto& identity = *frame.identity();
    const auto path = directory / ("frame-" + std::to_string(++sequence) + ".png");
    const nlohmann::json metadata{
        {"worldRunIdentifier", identity.worldRunIdentifier},
        {"snapshotRevision", identity.snapshotRevision},
        {"elapsedClock",
         {{"epochSeconds", identity.elapsedClock.epochSeconds}, {"localSeconds", identity.elapsedClock.localSeconds}}},
        {"width", surface->w},
        {"height", surface->h},
        {"view", describePlanetView(identity.view)},
        {"path", encodePath(path)}};
    files.push_back(path);
    writing = std::async(std::launch::async, storeImage, path, std::move(surface));
    return metadata;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "[capture] %s\n", failure.what());
    return nullptr;
}

std::optional<bool> FrameArchive::finish() try {
    if (!writing.valid()) {
        return true;
    }
    if (writing.wait_for(std::chrono::seconds(0)) != std::future_status::ready) {
        return std::nullopt;
    }
    return writing.get();
} catch (const std::exception& failure) {
    std::fprintf(stderr, "[capture] %s\n", failure.what());
    return false;
}

} // namespace derivean::application
