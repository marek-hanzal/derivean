#include "flight-terrain/FlightControls.hpp"
#include <cstdio>
#include <numbers>

namespace derivean::application::test::flightTerrain {
namespace {
// Same separated 8 km by 8 km workload as the CPU region update measurement.
Coverage blocks(unsigned moved, unsigned revision, const Coverage* previous) {
    ControlPoints shapes;
    for (unsigned index = 0; index < 64; ++index) {
        const double left = 1000. * (index % 8) - 4000;
        const unsigned row = index / 8;
        const double lower = 1000. * row - 4000;
        const double bottom = index < moved ? 100. : 0.;
        addBox(shapes, {left, lower, bottom}, {left + 960, lower + 960, bottom + 10});
    }
    return checked(buildCoverage(makeSource(std::move(shapes), revision), previous));
}

} // namespace

void checkTransfers(GraphicsDevice& graphics) {
    using Clock = std::chrono::steady_clock;
    const auto base = blocks(0, 1, nullptr);
    const auto one = blocks(1, 2, &base);
    const auto all = blocks(64, 3, &one);
    auto& resources = graphics.voxelTerrainResources().flight();
    resources.clear();
    std::shared_ptr<const render::FlightTerrain> terrain;
    const auto draw = [&](const Coverage& coverage, const char* stage, std::size_t changed) {
        const auto view = checked(engine::camera::projectFlight(
            {{0, 0, 8192}, {1, 0, 0}, {0, 0, 1}, -std::numbers::pi / 2}, coverage.source.revision, {0, 0, 1440, 900}));
        const auto start = Clock::now();
        if (!terrain || coverage.source.revision != terrain->revision) {
            terrain = prepare(coverage, nullptr, terrain.get());
        }
        const auto ready = Clock::now();
        double recorded = 0;
        auto image = renderImage(graphics, view, *terrain, {200000, {0, 0, 1}}, &recorded);
        const auto end = Clock::now();
        const auto transfer = resources.transfer();
        std::printf("[flight-terrain] 64 blocks 1440x900 | %s | pack %.4f record %.4f draw+readback %.4f ms | "
                    "uploaded %zu regions %zu B | reused %zu | released %zu | resident %zu B\n",
                    stage, std::chrono::duration<double, std::milli>(ready - start).count(), recorded,
                    std::chrono::duration<double, std::milli>(end - ready).count(), transfer.uploadedRegions,
                    transfer.uploadedBytes, transfer.reusedRegions, transfer.releasedRegions, transfer.residentBytes);
        require(transfer.uploadedRegions == changed && transfer.reusedRegions == 64 - changed,
                "unexpected number of device uploads on a stationary camera");
        return image;
    };
    const auto initial = draw(base, "cold payload", 64);
    requireSameImage(initial, draw(base, "paused", 0));
    draw(one, "one moved", 1);
    draw(all, "remaining moved", 63);
    draw(blocks(0, 4, &all), "all moved back", 64);
}
} // namespace derivean::application::test::flightTerrain
