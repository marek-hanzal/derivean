#include "resource/service/EmbeddedResourceBundle.hpp"

#include "resource/fn/DecompressEmbeddedResourceBundle.hpp"
#include "string-identifier/fn/DebugStringIdentifierRegistry.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"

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
        if (decompressionSucceeded_ && !descriptor_.manifestEntries.empty()) {
            try {
                sortedHashIndex_.clear();
                sortedHashIndex_.reserve(descriptor_.manifestEntries.size());
                for (std::size_t entryIndex = 0U; entryIndex < descriptor_.manifestEntries.size(); ++entryIndex) {
                    const EmbeddedResourceManifestEntry& entry = descriptor_.manifestEntries[entryIndex];
                    const engine::stringIdentifier::StringIdentifier identifier =
                        entry.resourceIdentifier.isValid()
                            ? entry.resourceIdentifier
                            : engine::stringIdentifier::hashStringIdentifier(entry.resourcePath);
                    sortedHashIndex_.push_back(IndexedManifestEntry{
                        .resourceIdentifier = identifier,
                        .manifestIndex = entryIndex,
                    });
                }
                std::ranges::sort(sortedHashIndex_,
                                  [](const IndexedManifestEntry& left, const IndexedManifestEntry& right) noexcept {
                                      if (left.resourceIdentifier != right.resourceIdentifier) {
                                          return left.resourceIdentifier < right.resourceIdentifier;
                                      }
                                      return left.manifestIndex < right.manifestIndex;
                                  });
                for (std::size_t index = 1U; index < sortedHashIndex_.size(); ++index) {
                    if (sortedHashIndex_[index - 1U].resourceIdentifier == sortedHashIndex_[index].resourceIdentifier) {
                        std::fprintf(stderr,
                                     "[resource-bundle] Duplicate StringIdentifier 0x%016llX detected in bundle %.*s\n",
                                     static_cast<unsigned long long>(sortedHashIndex_[index].resourceIdentifier.value),
                                     static_cast<int>(descriptor_.bundleName.size()), descriptor_.bundleName.data());
                        sortedHashIndex_.clear();
                        alignedStorage_.reset();
                        alignedBaseOffset_ = 0U;
                        decompressionSucceeded_ = false;
                        break;
                    }
                }
                if (decompressionSucceeded_) {
                    if constexpr (engine::stringIdentifier::isDebugStringIdentifierRegistryEnabled()) {
                        for (const IndexedManifestEntry& indexedEntry : sortedHashIndex_) {
                            const EmbeddedResourceManifestEntry& manifestEntry =
                                descriptor_.manifestEntries[indexedEntry.manifestIndex];
                            static_cast<void>(engine::stringIdentifier::registerDebugStringIdentifier(
                                indexedEntry.resourceIdentifier, manifestEntry.resourcePath));
                        }
                    }
                }
            } catch (...) {
                sortedHashIndex_.clear();
                alignedStorage_.reset();
                alignedBaseOffset_ = 0U;
                decompressionSucceeded_ = false;
            }
        }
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

EmbeddedResourceView EmbeddedResourceBundle::findResourceByIdentifier(
    engine::stringIdentifier::StringIdentifier resourceIdentifier) const noexcept {
    ensureDecompressed();
    if (!decompressionSucceeded_ || resourceIdentifier.isEmpty() || sortedHashIndex_.empty()) {
        return EmbeddedResourceView{nullptr, 0U};
    }

    const auto indexIterator = std::lower_bound(
        sortedHashIndex_.begin(), sortedHashIndex_.end(), resourceIdentifier,
        [](const IndexedManifestEntry& entry, engine::stringIdentifier::StringIdentifier targetIdentifier) noexcept {
            return entry.resourceIdentifier < targetIdentifier;
        });
    if (indexIterator == sortedHashIndex_.end() || indexIterator->resourceIdentifier != resourceIdentifier) {
        return EmbeddedResourceView{nullptr, 0U};
    }
    const EmbeddedResourceManifestEntry& entry = descriptor_.manifestEntries[indexIterator->manifestIndex];
    const std::uint8_t* const dataPointer = alignedStorage_.get() + alignedBaseOffset_ + entry.uncompressedOffsetBytes;
    return EmbeddedResourceView{dataPointer, entry.uncompressedSizeBytes};
}

EmbeddedResourceView EmbeddedResourceBundle::findResource(std::string_view resourcePath) const noexcept {
    ensureDecompressed();
    if (!decompressionSucceeded_ || resourcePath.empty() || sortedHashIndex_.empty()) {
        return EmbeddedResourceView{nullptr, 0U};
    }

    const engine::stringIdentifier::StringIdentifier targetIdentifier =
        engine::stringIdentifier::hashStringIdentifier(resourcePath);
    auto indexIterator = std::lower_bound(
        sortedHashIndex_.begin(), sortedHashIndex_.end(), targetIdentifier,
        [](const IndexedManifestEntry& entry, engine::stringIdentifier::StringIdentifier identifier) noexcept {
            return entry.resourceIdentifier < identifier;
        });
    while (indexIterator != sortedHashIndex_.end() && indexIterator->resourceIdentifier == targetIdentifier) {
        const EmbeddedResourceManifestEntry& entry = descriptor_.manifestEntries[indexIterator->manifestIndex];
        if (entry.resourcePath == resourcePath) {
            const std::uint8_t* const dataPointer =
                alignedStorage_.get() + alignedBaseOffset_ + entry.uncompressedOffsetBytes;
            return EmbeddedResourceView{dataPointer, entry.uncompressedSizeBytes};
        }
        ++indexIterator;
    }
    return EmbeddedResourceView{nullptr, 0U};
}

std::span<const std::byte> EmbeddedResourceBundle::findResourceBytes(std::string_view resourcePath) const noexcept {
    const EmbeddedResourceView resourceView = findResource(resourcePath);
    if (resourceView.isEmpty()) {
        return {};
    }
    return std::as_bytes(std::span<const std::uint8_t>{resourceView.dataPointer, resourceView.byteCount});
}

std::span<const std::byte> EmbeddedResourceBundle::findResourceBytesByIdentifier(
    engine::stringIdentifier::StringIdentifier resourceIdentifier) const noexcept {
    const EmbeddedResourceView resourceView = findResourceByIdentifier(resourceIdentifier);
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
