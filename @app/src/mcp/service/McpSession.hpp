#pragma once

#include "frame-capture/service/FrameArchive.hpp"
#include "local-socket/service/LocalJsonRpcTransport.hpp"

#include <memory>
#include <nlohmann/json_fwd.hpp>

namespace derivean::application {

struct McpTools;

class McpSession {
  public:
    McpSession();
    ~McpSession();
    McpSession(const McpSession&) = delete;
    McpSession& operator=(const McpSession&) = delete;

    [[nodiscard]] bool open();

    [[nodiscard]] nlohmann::json capture(const PresentedFrame& frame);

    void poll(const McpTools& tools);

  private:
    [[nodiscard]] bool serve(const McpTools& tools);
    render::localSocket::LocalJsonRpcTransport transport;
    FrameArchive archive;
    std::unique_ptr<nlohmann::json> reply;
    bool initialized = false;
};

} // namespace derivean::application
