#pragma once

#include "cooling-settling-inspector/schema/CoolingSettlingPreviewResult.hpp"

#include <condition_variable>
#include <mutex>
#include <optional>
#include <stop_token>
#include <thread>

namespace derivean::application::ui {

class CoolingSettlingPreviewWorker {
public:
    explicit CoolingSettlingPreviewWorker(bool compareConvection = false);
    ~CoolingSettlingPreviewWorker();

    CoolingSettlingPreviewWorker(const CoolingSettlingPreviewWorker&) = delete;
    CoolingSettlingPreviewWorker& operator=(const CoolingSettlingPreviewWorker&) = delete;

    void request(double elapsedSeconds);
    [[nodiscard]] std::optional<CoolingSettlingPreviewResult> takeReady();

private:
    void run(std::stop_token lifetimeStop);

    std::mutex mutex_;
    std::condition_variable_any wake_;
    std::optional<double> pendingSeconds_;
    std::optional<CoolingSettlingPreviewResult> ready_;
    std::stop_source activeStop_;
    const bool compareConvection_;
    std::jthread worker_;
};

} // namespace derivean::application::ui
