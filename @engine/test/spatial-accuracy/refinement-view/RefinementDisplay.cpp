#include "RefinementDisplay.hpp"

#include "RefinementData.hpp"
#include <cstdio>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <string_view>
#include <system_error>

namespace derivean::engine::test::spatialAccuracy {
namespace {
constexpr std::string_view style =
#include "RefinementStyle.html.inc"
    ;
constexpr std::string_view markup =
#include "RefinementMarkup.html.inc"
    ;
constexpr std::string_view charts =
#include "RefinementChart.html.inc"
    ;
constexpr std::string_view interaction =
#include "RefinementInteraction.html.inc"
    ;

} // namespace

bool checkRefinementDisplay() try {
    const std::filesystem::path destination = ".out/spatial-accuracy/refinement.html";
    std::filesystem::create_directories(destination.parent_path());
    auto temporary = destination;
    temporary += ".pending";
    try {
        std::ofstream page;
        page.exceptions(std::ios::failbit | std::ios::badbit);
        page.imbue(std::locale::classic());
        page.open(temporary, std::ios::binary | std::ios::trunc);
        page << style << markup << std::setprecision(std::numeric_limits<double>::max_digits10);
        refinementView::writeDisplayData(page);
        page << charts << interaction;
        page.close();
        std::filesystem::rename(temporary, destination);
    } catch (...) {
        std::error_code cleanup;
        std::filesystem::remove(temporary, cleanup);
        throw;
    }
    std::printf("refinement display: %s\n", std::filesystem::absolute(destination).string().c_str());
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "refinement display failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test::spatialAccuracy
