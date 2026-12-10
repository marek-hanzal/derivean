#pragma once

#include <cstddef>
#include <span>
#include <string_view>

namespace derivean::application {

class McpStandardStreams {
  public:
    McpStandardStreams() = default;
    ~McpStandardStreams();
    McpStandardStreams(const McpStandardStreams&) = delete;
    McpStandardStreams& operator=(const McpStandardStreams&) = delete;

    [[nodiscard]] bool open();
    // Positive counts are progress, zero means retry later, negative means closed or failed.
    [[nodiscard]] std::ptrdiff_t read(std::span<char> buffer) const;
    [[nodiscard]] std::ptrdiff_t write(std::string_view bytes) const;
    [[nodiscard]] bool inputDisconnected() const;

  private:
    int outputDescriptor = -1;
};

} // namespace derivean::application
