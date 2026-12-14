#include "GpuContractTests.hpp"
#include "voxel-terrain/Contracts.hpp"

#include <cstdio>
#include <exception>

namespace derivean::application::test {

bool verifyVoxelTerrain(render::device::GraphicsDevice& graphics) {
    using namespace voxelTerrain;

    constexpr struct {
        const char* name;
        void (*run)(render::device::GraphicsDevice&);
    } cases[]{
        {"slope", checkSlope},
        {"overhang", checkOverhang},
        {"inclined layer", checkInclinedLayer},
        {"material appearance", checkMaterialAppearance},
        {"published revision", checkPublishedRevision},
    };

    bool passed = true;
    for (const auto& test : cases) {
        try {
            test.run(graphics);
            std::printf("[voxel-terrain] %s | PASS\n", test.name);
        } catch (const std::exception& failure) {
            std::fprintf(stderr, "[voxel-terrain] %s | FAIL | %s\n", test.name, failure.what());
            passed = false;
        }
    }
    return passed;
}

} // namespace derivean::application::test
