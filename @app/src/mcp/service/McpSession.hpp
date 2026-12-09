#pragma once

#include "mcp/service/McpStandardStreams.hpp"

#include <string>

namespace derivean::application {

struct McpTools;

class McpSession {
public:
    [[nodiscard]] bool open();
    // Run at a scene frame boundary. False means the client disconnected.
    [[nodiscard]] bool poll(const McpTools& tools);

private:
    McpStandardStreams streams;
    std::string input;
    std::string pendingReply;
    bool discardingLine = false;
    bool initialized = false;
};

} // namespace derivean::application
