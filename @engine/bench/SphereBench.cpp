#include "game/type/Game.hpp"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <thread>

using namespace derivean;

int main(int argc, char** argv) {
    PlanetOptions options{};
    if (argc > 1) options.age = std::strtod(argv[1], nullptr);
    const auto t0 = std::chrono::steady_clock::now();
    Game game(options);
    const double bootMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();

    Command cmd{};
    cmd.elapsed = 1.0 / 60.0;
    cmd.active = true;
    cmd.direction = {0, 0, -1};

    double maxMs = 0, sumMs = 0;
    int frames = 0;
    const auto t1 = std::chrono::steady_clock::now();
    for (int i = 0; i < 180; ++i) {
        const Frame frame = advance(game, cmd);
        maxMs = std::max(maxMs, frame.nativeMs);
        sumMs += frame.nativeMs;
        ++frames;
        if (frame.streamingReady && frame.farReady) break;
        std::this_thread::sleep_for(std::chrono::milliseconds(4));
    }
    const double settleMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t1).count();
    std::printf("sphere-bench  age %.2g yr  boot %.1f ms  settle %.1f ms (%d frames, avg %.2f ms, max %.2f ms)\n",
                options.age, bootMs, settleMs, frames, sumMs / frames, maxMs);
    return 0;
}
