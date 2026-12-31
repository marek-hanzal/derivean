#include "local-socket/service/LocalJsonRpcTransport.hpp"

#include <array>
#include <string_view>
#include <utility>

namespace derivean::render::localSocket {

bool LocalJsonRpcTransport::open() {
    return socket_.open();
}

void LocalJsonRpcTransport::queueReplyLine(std::string replyLine) {
    pendingReply_ = std::move(replyLine);
    if (!pendingReply_.empty() && pendingReply_.back() != '\n') {
        pendingReply_.push_back('\n');
    }
    sentBytes_ = 0U;
    stalledSince_.reset();
}

void LocalJsonRpcTransport::acceptIfDisconnected() noexcept {
    if (!socket_.connected()) {
        socket_.acceptConnection();
    }
}

void LocalJsonRpcTransport::disconnectAndReset() noexcept {
    socket_.disconnect();
    sentBytes_ = 0U;
    inputBuffer_.clear();
    pendingReply_.clear();
    stalledSince_.reset();
    discardingOversizedLine_ = false;
}

LinePollStatus LocalJsonRpcTransport::pollLine(std::string& lineOut, bool& oversizedOut) {
    lineOut.clear();
    oversizedOut = false;

    if (!pendingReply_.empty()) {
        const int writtenBytes = socket_.send(std::string_view(pendingReply_).substr(sentBytes_));
        if (writtenBytes < 0) {
            return LinePollStatus::Disconnected;
        }
        if (writtenBytes == 0) {
            const auto nowClock = std::chrono::steady_clock::now();
            if (!stalledSince_) {
                stalledSince_ = nowClock;
            }
            return (nowClock - *stalledSince_ < std::chrono::seconds(10)) ? LinePollStatus::Idle
                                                                          : LinePollStatus::Disconnected;
        }
        stalledSince_.reset();
        sentBytes_ += static_cast<std::size_t>(writtenBytes);
        if (sentBytes_ < pendingReply_.size()) {
            return LinePollStatus::Idle;
        }
        sentBytes_ = 0U;
        pendingReply_.clear();
    }

    auto newlinePosition = inputBuffer_.find('\n');
    if (newlinePosition == std::string::npos) {
        std::array<char, 4096> receiveChunk{};
        const int receivedBytes = socket_.receive(receiveChunk);
        if (receivedBytes == 0) {
            // Reject contenders only after draining any bytes and EOF of a previous connection.
            socket_.acceptConnection();
            return LinePollStatus::Idle;
        }
        if (receivedBytes < 0) {
            return LinePollStatus::Disconnected;
        }
        inputBuffer_.append(receiveChunk.data(), static_cast<std::size_t>(receivedBytes));
        newlinePosition = inputBuffer_.find('\n');
    }
    if (newlinePosition == std::string::npos) {
        if (discardingOversizedLine_ || inputBuffer_.size() > maximumLineBytes) {
            discardingOversizedLine_ = true;
            inputBuffer_.clear();
        }
        return LinePollStatus::Idle;
    }

    oversizedOut = discardingOversizedLine_ || newlinePosition > maximumLineBytes;
    if (!oversizedOut) {
        lineOut.assign(inputBuffer_.data(), newlinePosition);
    }
    inputBuffer_.erase(0U, newlinePosition + 1U);
    discardingOversizedLine_ = false;
    return LinePollStatus::LineReady;
}

} // namespace derivean::render::localSocket
