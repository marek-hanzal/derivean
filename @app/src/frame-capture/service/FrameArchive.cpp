#include "frame-capture/service/FrameArchive.hpp"

#include "device/fn/WriteSurfacePngFile.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include <chrono>
#include <cstdio>
#include <nlohmann/json.hpp>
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
    std::string errorMessage;
    if (!render::device::writeSurfaceToPngFile(surface.get(), path, &errorMessage)) {
        if (!errorMessage.empty()) {
            std::fprintf(stderr, "[capture] %s\n", errorMessage.c_str());
        }
        return false;
    }
    return true;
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
    if (writing.valid() || !frame.identity()) {
        return nullptr;
    }
    auto surface = frame.download();
    if (!surface) {
        return nullptr;
    }
    const auto& identity = *frame.identity();
    auto path = directory / ("frame-" + std::to_string(++sequence) + ".png");
    nlohmann::json metadata{{"width", surface->w},
                            {"height", surface->h},
                            {"inspectorVisible", identity.inspectorVisible},
                            {"path", encodePath(path)}};
    const auto viewport = identity.viewport;
    if (viewport.w > 0 && viewport.h > 0) {
        metadata["viewport"] = {{"x", viewport.x}, {"y", viewport.y}, {"width", viewport.w}, {"height", viewport.h}};
    }
    writing = std::async(std::launch::async, [this, path = std::move(path), surface = std::move(surface)]() mutable {
        core::threading::applyCurrentThreadQualityOfService(core::threading::ThreadQualityOfService::EfficiencyCore);
        // Only this writer touches the archive until joined by finish() or destruction.
        constexpr std::size_t retainedFrames = 8;
        files.push_back(std::move(path));
        if (!storeImage(files.back(), std::move(surface))) {
            files.pop_back();
            return false;
        }
        if (files.size() > retainedFrames) {
            if (!removeImage(files.front())) {
                removeImage(files.back());
                files.pop_back();
                return false;
            }
            files.pop_front();
        }
        return true;
    });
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
