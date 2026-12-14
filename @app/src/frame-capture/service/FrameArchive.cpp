#include "frame-capture/service/FrameArchive.hpp"

#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include <chrono>
#include <cstdio>
#include <fstream>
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

bool storeImage(const std::filesystem::path& path, const std::filesystem::path& temporary,
                PresentedFrame::Surface surface) try {
    // SDL_SavePNG can report success on a short file write. Encode in memory
    // and require both a full write and a successful close before publishing.
    std::unique_ptr<SDL_IOStream, decltype(&SDL_CloseIO)> encoded(SDL_IOFromDynamicMem(), SDL_CloseIO);
    if (!encoded || !SDL_SavePNG_IO(surface.get(), encoded.get(), false)) {
        return false;
    }
    const auto size = SDL_GetIOSize(encoded.get());
    const auto properties = SDL_GetIOProperties(encoded.get());
    const auto* bytes =
        static_cast<const char*>(SDL_GetPointerProperty(properties, SDL_PROP_IOSTREAM_DYNAMIC_MEMORY_POINTER, nullptr));
    if (size <= 0 || !bytes) {
        return false;
    }
    std::error_code error;
    std::ofstream output(temporary, std::ios::binary);
    output.write(bytes, size);
    output.close();
    if (!output || std::filesystem::file_size(temporary, error) != static_cast<std::uintmax_t>(size) || error) {
        return false;
    }
    std::filesystem::rename(temporary, path, error);
    return !error;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "[capture] %s\n", failure.what());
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
        engine::threading::applyCurrentThreadQualityOfService(
            engine::threading::ThreadQualityOfService::EfficiencyCore);
        // Only this writer touches the archive until joined by finish() or destruction.
        constexpr std::size_t retainedFrames = 8;
        auto temporary = path;
        temporary += ".part";
        files.push_back(std::move(path));
        if (!storeImage(files.back(), temporary, std::move(surface))) {
            removeImage(temporary);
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
