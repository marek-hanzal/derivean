#pragma once

#include "resource/schema/EmbeddedResourceBundleDescriptor.hpp"
#include "resource/schema/EmbeddedResourceBundleMetrics.hpp"
#include "resource/schema/EmbeddedResourceView.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <span>
#include <string_view>
#include <vector>

namespace derivean::terrain {

class EmbeddedResourceBundle {
  public:
    explicit EmbeddedResourceBundle(EmbeddedResourceBundleDescriptor descriptor) noexcept;

    EmbeddedResourceBundle(const EmbeddedResourceBundle&) = delete;
    EmbeddedResourceBundle& operator=(const EmbeddedResourceBundle&) = delete;

    [[nodiscard]] EmbeddedResourceView findResource(std::string_view resourcePath) const noexcept;
    [[nodiscard]] EmbeddedResourceView findResourceByIdentifier(
        engine::stringIdentifier::StringIdentifier resourceIdentifier) const noexcept;
    [[nodiscard]] std::span<const std::byte> findResourceBytes(std::string_view resourcePath) const noexcept;
    [[nodiscard]] std::span<const std::byte> findResourceBytesByIdentifier(
        engine::stringIdentifier::StringIdentifier resourceIdentifier) const noexcept;
    [[nodiscard]] EmbeddedResourceBundleMetrics metrics() const noexcept;

  private:
    struct IndexedManifestEntry {
        engine::stringIdentifier::StringIdentifier resourceIdentifier{};
        std::size_t manifestIndex = 0U;
    };

    void ensureDecompressed() const noexcept;

    EmbeddedResourceBundleDescriptor descriptor_{};
    mutable std::once_flag initializationFlag_{};
    mutable std::unique_ptr<std::uint8_t[]> alignedStorage_{};
    mutable std::size_t alignedBaseOffset_ = 0U;
    mutable std::vector<IndexedManifestEntry> sortedHashIndex_{};
    mutable double decompressionMilliseconds_ = 0.0;
    mutable bool decompressionSucceeded_ = false;
};

} // namespace derivean::terrain
