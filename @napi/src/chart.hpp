#pragma once

#include "game/type/Game.hpp"

#include <napi.h>

#include <condition_variable>
#include <memory>
#include <mutex>

namespace derivean {

class ChartGate {
public:
    ChartGate();
    ~ChartGate();
    ChartGate(const ChartGate&) = delete;
    ChartGate& operator=(const ChartGate&) = delete;

    void wait();

    struct Readers {
        std::mutex mutex;
        std::condition_variable idle;
        int count{};
    };
    const std::shared_ptr<Readers>& readers() const { return readers_; }

private:
    std::shared_ptr<Readers> readers_;
};

// chart({x, z, span, size, unless?}) → Promise<Chart | null>; samples directly from the 3D sphere.
Napi::Value requestChart(const Napi::CallbackInfo& info, const Game& game, ChartGate& gate);

} // namespace derivean
