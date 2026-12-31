#pragma once

#include "frame-capture/service/FrameArchive.hpp"
#include "local-socket/service/LocalJsonRpcTransport.hpp"

namespace derivean::application {

struct McpTools;

class McpSession {
  public:
    [[nodiscard]] bool open();

    [[nodiscard]] nlohmann::json capture(const PresentedFrame& frame);

    void poll(const McpTools& tools);

  private:
    [[nodiscard]] bool serve(const McpTools& tools);
    render::localSocket::LocalJsonRpcTransport transport;
    FrameArchive archive;
    nlohmann::json reply;
    bool initialized = false;
};

} // namespace derivean::application
