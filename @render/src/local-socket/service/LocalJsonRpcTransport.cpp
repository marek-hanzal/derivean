#include "local-socket/service/LocalJsonRpcTransport.hpp"

#include <array>
#include <string_view>
#include <utility>

namespace derivean::render::localSocket {

bool LocalJsonRpcTransport::open() {
    return socket_.open();
}

void LocalJsonRpcTransport::queueReplyLine(std::string replyLine) {
    if (outboundFailed_) {
        return;
    }
    if (sentBytes_ > 0U) {
        pendingReply_.erase(0U, sentBytes_);
        sentBytes_ = 0U;
    }
    const bool needsNewline = !replyLine.empty() && replyLine.back() != '\n';
    const std::size_t additionalBytes = replyLine.size() + (needsNewline ? 1U : 0U);
    if (additionalBytes > maximumOutgoingBytes || pendingReply_.size() > maximumOutgoingBytes - additionalBytes) {
        outboundFailed_ = true;
        pendingReply_.clear();
        sentBytes_ = 0U;
        stalledSince_.reset();
        return;
    }
    if (pendingReply_.empty()) {
        pendingReply_ = std::move(replyLine);
    } else {
        pendingReply_.append(replyLine);
    }
    if (needsNewline) {
        pendingReply_.push_back('\n');
    }
    static_cast<void>(flushPendingOutbound());
}

bool LocalJsonRpcTransport::flushPendingOutbound() noexcept {
    if (outboundFailed_) {
        return false;
    }
    while (sentBytes_ < pendingReply_.size()) {
        const std::string_view remainingBytes(pendingReply_.data() + sentBytes_, pendingReply_.size() - sentBytes_);
        const int writtenBytes = socket_.send(remainingBytes);
        if (writtenBytes < 0) {
            outboundFailed_ = true;
            pendingReply_.clear();
            sentBytes_ = 0U;
            stalledSince_.reset();
            return false;
        }
        if (writtenBytes == 0) {
            const auto nowClock = std::chrono::steady_clock::now();
            if (!stalledSince_) {
                stalledSince_ = nowClock;
            }
            if (nowClock - *stalledSince_ >= std::chrono::seconds(10)) {
                outboundFailed_ = true;
                pendingReply_.clear();
                sentBytes_ = 0U;
                stalledSince_.reset();
                return false;
            }
            return true;
        }
        stalledSince_.reset();
        sentBytes_ += static_cast<std::size_t>(writtenBytes);
    }
    if (!pendingReply_.empty()) {
        pendingReply_.clear();
        sentBytes_ = 0U;
    }
    return true;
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
    readClosed_ = false;
    outboundFailed_ = false;
}

LinePollStatus LocalJsonRpcTransport::pollLine(std::string& lineOut, bool& oversizedOut) {
    lineOut.clear();
    oversizedOut = false;

    if (outboundFailed_) {
        return LinePollStatus::Disconnected;
    }
    if (!pendingReply_.empty()) {
        if (!flushPendingOutbound()) {
            return LinePollStatus::Disconnected;
        }
        if (!pendingReply_.empty()) {
            return LinePollStatus::Idle;
        }
    }

    auto newlinePosition = inputBuffer_.find('\n');
    if (newlinePosition == std::string::npos) {
        if (readClosed_) {
            return LinePollStatus::Disconnected;
        }
        std::array<char, 4096> receiveChunk{};
        const int receivedBytes = socket_.receive(receiveChunk);
        if (receivedBytes == 0) {
            // Reject contenders only after draining any bytes and EOF of a previous connection.
            socket_.acceptConnection();
            return LinePollStatus::Idle;
        }
        if (receivedBytes == -1) {
            readClosed_ = true;
            return pendingReply_.empty() ? LinePollStatus::Disconnected : LinePollStatus::Idle;
        }
        if (receivedBytes < -1) {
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
