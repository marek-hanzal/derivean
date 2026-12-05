#include "geomorphology/fn/CascadeCache.hpp"

#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <sstream>

#if defined(_WIN32)
#include <io.h>
#else
#include <unistd.h>
#endif

namespace derivean::geomorphology {
namespace {

bool writeFileAtomic(const std::filesystem::path& path, std::span<const uint8_t> data) {
    static std::atomic<uint64_t> tmpCounter{0};
    std::error_code ec;
    if (path.has_parent_path()) std::filesystem::create_directories(path.parent_path(), ec);
    const uint64_t seq = tmpCounter.fetch_add(1u, std::memory_order_relaxed);
    const std::filesystem::path tmp = path.parent_path() / (path.filename().string() + "." + std::to_string(seq) + ".tmp");

    std::FILE* fp = std::fopen(tmp.string().c_str(), "wb");
    if (!fp) return false;
    const size_t written = data.empty() ? 0u : std::fwrite(data.data(), 1u, data.size(), fp);
    const bool flushed = (written == data.size()) && (std::fflush(fp) == 0);
    bool synced = flushed;
    if (synced) {
#if defined(_WIN32)
        synced = (_commit(_fileno(fp)) == 0);
#else
        synced = (::fsync(::fileno(fp)) == 0);
#endif
    }
    const bool closed = (std::fclose(fp) == 0);
    if (!synced || !closed) {
        std::filesystem::remove(tmp, ec);
        return false;
    }
    std::filesystem::rename(tmp, path, ec);
    if (ec) {
        std::filesystem::remove(tmp, ec);
        return false;
    }
    return true;
}

} // namespace

bool writeCascadeTileFile(const std::filesystem::path& path, const CascadeTile& tile) {
    const std::vector<uint8_t> bytes = encodeCascadeTile(tile);
    if (bytes.empty()) return false;
    return writeFileAtomic(path, bytes);
}

std::optional<CascadeTile> readCascadeTileFile(const std::filesystem::path& path, uint32_t expectedPhysicsVersion) {
    std::ifstream in(path, std::ios::binary | std::ios::ate);
    if (!in) return std::nullopt;
    const auto endPos = in.tellg();
    if (endPos < std::streamoff(56)) return std::nullopt;
    std::vector<uint8_t> bytes(static_cast<size_t>(endPos));
    in.seekg(0, std::ios::beg);
    if (!in.read(reinterpret_cast<char*>(bytes.data()), std::streamsize(bytes.size()))) return std::nullopt;
    return decodeCascadeTile(bytes, expectedPhysicsVersion);
}

std::filesystem::path cascadeTileCachePath(const std::filesystem::path& root,
                                           uint64_t seed,
                                           uint64_t snapshotRevision,
                                           uint32_t physicsModelVersion,
                                           geometry::TileKey key) {
    std::ostringstream dir;
    dir << "s" << std::hex << std::setfill('0') << std::setw(16) << seed
        << "_r" << std::dec << snapshotRevision << "_p" << physicsModelVersion;
    std::ostringstream name;
    name << "f" << unsigned(key.face) << "_l" << unsigned(key.level)
         << "_" << std::hex << std::setfill('0') << std::setw(16) << geometry::packTileKey(key) << ".drvt";
    return root / dir.str() / name.str();
}

std::filesystem::path defaultCascadeCacheRoot() {
#if defined(__APPLE__)
    if (const char* home = std::getenv("HOME"); home && home[0] != '\0') {
        return std::filesystem::path(home) / "Library" / "Caches" / "DeRivean" / "cascade";
    }
#elif defined(_WIN32)
    if (const char* localAppData = std::getenv("LOCALAPPDATA"); localAppData && localAppData[0] != '\0') {
        return std::filesystem::path(localAppData) / "DeRivean" / "cascade";
    }
#else
    if (const char* xdg = std::getenv("XDG_CACHE_HOME"); xdg && xdg[0] != '\0') {
        return std::filesystem::path(xdg) / "derivean" / "cascade";
    }
    if (const char* home = std::getenv("HOME"); home && home[0] != '\0') {
        return std::filesystem::path(home) / ".cache" / "derivean" / "cascade";
    }
#endif
    return std::filesystem::temp_directory_path() / "derivean-cascade";
}

} // namespace derivean::geomorphology
