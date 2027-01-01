#include "resource/service/EmbeddedResourceBundle.hpp"

#include "resource/fn/DecompressEmbeddedResourceBundle.hpp"

#include <algorithm>
#include <cstdio>
#include <cstdlib>

namespace derivean::terrain {

EmbeddedResourceBundle::EmbeddedResourceBundle(EmbeddedResourceBundleDescriptor descriptor) noexcept
    : descriptor_(descriptor) {
}

void EmbeddedResourceBundle::ensureDecompressed() const noexcept {
    std::call_once(initializationFlag_, [this]() noexcept {
        decompressionSucceeded_ = decompressEmbeddedResourceBundle(descriptor_, alignedStorage_, alignedBaseOffset_,
                                                                   decompressionMilliseconds_);
        const char* const logEnvironmentValue = std::getenv("DERIVEAN_LOG_RESOURCE_BUNDLES");
        if (logEnvironmentValue != nullptr && logEnvironmentValue[0] == '1') {
            std::fprintf(stderr,
                         "[resource-bundle] %.*s entries=%zu compressed=%zu uncompressed=%zu decompressionMs=%.3f "
                         "succeeded=%s\n",
                         static_cast<int>(descriptor_.bundleName.size()), descriptor_.bundleName.data(),
                         descriptor_.manifestEntries.size(), descriptor_.compressedBytes.size(),
                         descriptor_.totalUncompressedSizeBytes, decompressionMilliseconds_,
                         decompressionSucceeded_ ? "true" : "false");
        }
    });
}

EmbeddedResourceView EmbeddedResourceBundle::findResource(std::string_view resourcePath) const noexcept {
    ensureDecompressed();
    if (!decompressionSucceeded_ || descriptor_.manifestEntries.empty()) {
        return EmbeddedResourceView{nullptr, 0U};
    }

    const auto entryIterator =
        std::lower_bound(descriptor_.manifestEntries.begin(), descriptor_.manifestEntries.end(), resourcePath,
                         [](const EmbeddedResourceManifestEntry& entry, std::string_view targetPath) noexcept {
                             return entry.resourcePath < targetPath;
                         });
    if (entryIterator == descriptor_.manifestEntries.end() || entryIterator->resourcePath != resourcePath) {
        return EmbeddedResourceView{nullptr, 0U};
    }
    const std::uint8_t* const dataPointer =
        alignedStorage_.get() + alignedBaseOffset_ + entryIterator->uncompressedOffsetBytes;
    return EmbeddedResourceView{dataPointer, entryIterator->uncompressedSizeBytes};
}

std::span<const std::byte> EmbeddedResourceBundle::findResourceBytes(std::string_view resourcePath) const noexcept {
    const EmbeddedResourceView resourceView = findResource(resourcePath);
    if (resourceView.isEmpty()) {
        return {};
    }
    return std::as_bytes(std::span<const std::uint8_t>{resourceView.dataPointer, resourceView.byteCount});
}

EmbeddedResourceBundleMetrics EmbeddedResourceBundle::metrics() const noexcept {
    ensureDecompressed();
    return EmbeddedResourceBundleMetrics{
        .bundleName = descriptor_.bundleName,
        .entryCount = descriptor_.manifestEntries.size(),
        .compressedByteCount = descriptor_.compressedBytes.size(),
        .uncompressedByteCount = descriptor_.totalUncompressedSizeBytes,
        .decompressionMilliseconds = decompressionMilliseconds_,
        .decompressionSucceeded = decompressionSucceeded_,
    };
}

} // namespace derivean::terrain
