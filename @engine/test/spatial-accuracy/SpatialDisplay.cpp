#include "SpatialDisplay.hpp"

#include "cuts/LayerCuts.hpp"
#include "cuts/SphereCuts.hpp"
#include <cstdio>
#include <exception>
#include <filesystem>
#include <fstream>
#include <system_error>

namespace derivean::engine::test::spatialAccuracy {
namespace {
constexpr auto pageHeader =
#include "cuts/DisplayPage.html.inc"
    ;
constexpr auto pageInteraction =
#include "cuts/DisplayInteraction.html.inc"
    ;
} // namespace

bool checkSpatialDisplay() try {
    const std::filesystem::path destination = ".out/spatial-accuracy/index.html";
    std::filesystem::create_directories(destination.parent_path());
    auto temporary = destination;
    temporary += ".pending";
    try {
        std::ofstream page;
        page.exceptions(std::ios::failbit | std::ios::badbit);
        page.open(temporary, std::ios::binary | std::ios::trunc);
        page << pageHeader;
        cuts::writeLayerCuts(page);
        cuts::writeSphereCuts(page);
        page << pageInteraction;
        page.close();
        std::filesystem::rename(temporary, destination);
    } catch (...) {
        std::error_code cleanup;
        std::filesystem::remove(temporary, cleanup);
        throw;
    }
    std::printf("spatial display: %s\n", std::filesystem::absolute(destination).string().c_str());
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "spatial display: %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test::spatialAccuracy
