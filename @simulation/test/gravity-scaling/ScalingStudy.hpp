#pragma once
#include "gravity-scaling/CubeChecks.hpp"
#include "gravity-scaling/TreeMeasurement.hpp"
#include <charconv>

namespace derivean::simulation::test::gravityScaling {
inline void verify(unsigned cellsPerAxis, Shape shape, const world::MatterView& matter,
                   const GravityMechanics& original, const CubeReference& reference) {
    const auto sample = checked(gravityAt(original.field, probeMeters));
    const double widthMeters = cellWidthMeters(cellsPerAxis);
    for (auto [change, name] : {std::pair{Change::translated, "translation"},
                                {Change::rotated, "rotation"},
                                {Change::reversed, "reversal"},
                                {Change::original, "reindex"},
                                {Change::exchanged, "exchange"}}) {
        std::cout << name << '\n';
        const auto next = change == Change::original ? reindex(matter) : inventory(cellsPerAxis, shape, change);
        const auto field = checked(gravity::assembleGravityField(next->fields));
        const auto probe = checked(gravityAt(field, position(probeMeters, change)));
        const auto mechanics =
            change == Change::original ? measureProduction(field) : compareMethods(field, widthMeters, false);
        if (change == Change::exchanged) {
            const auto updated = refinedReference(*next->fields, widthMeters);
            checkProbe(updated.probe, probe, 1e-10);
            checkCubes(updated, mechanics, widthMeters);
            checkResponse(reference, updated, original, mechanics);
            checkProbe(sample, checked(gravityAt(original.field, probeMeters)), 0);
        } else {
            auto expected = sample;
            if (change == Change::rotated) {
                expected.accelerationMetersPerSecondSquared = turn(expected.accelerationMetersPerSecondSquared);
            }
            const bool replay = change == Change::original;
            checkProbe(expected, probe, replay ? 0 : 1e-10);
            checkVolumes(original, mechanics, widthMeters, change, replay ? 0 : 1e-4);
        }
    }
}

inline int runStudy(int argumentCount, char** arguments) try {
    if (argumentCount != 4) {
        throw std::invalid_argument("Usage: gravity-scaling cube|sphere|deformed cellsPerAxis "
                                    "field|production|direct|automatic|compare|verify");
    }
    const std::string_view geometry = arguments[1];
    const std::string_view count = arguments[2];
    const std::string_view mode = arguments[3];
    if (geometry != "cube" && geometry != "sphere" && geometry != "deformed") {
        throw std::invalid_argument("Expected cube, sphere or deformed");
    }
    const Shape shape = geometry == "sphere" ? Shape::steppedSphere : Shape::cube;
    const bool deformed = geometry == "deformed";
    if (deformed && mode == "verify") {
        throw std::invalid_argument("The independent cube integral excludes deformed cells");
    }
    unsigned cellsPerAxis{};
    const auto parsed = std::from_chars(count.begin(), count.end(), cellsPerAxis);
    if (parsed.ec != std::errc{} || parsed.ptr != count.end() || cellsPerAxis < 2 || cellsPerAxis > 100 ||
        cellsPerAxis % 2 != 0) {
        throw std::invalid_argument("Expected even cellsPerAxis from 2 through 100");
    }
    if (mode != "field" && mode != "production" && mode != "direct" && mode != "automatic" && mode != "compare" &&
        mode != "verify") {
        throw std::invalid_argument("Unknown scaling study mode");
    }
    std::cout << std::unitbuf << std::setprecision(13) << geometry << " cellsPerAxis=" << cellsPerAxis
              << " mode=" << mode << '\n';
    const auto matter = inventory(cellsPerAxis, shape, deformed ? Change::deformed : Change::original);
    const auto field = measureAssembly(matter);
    if (mode == "field") {
        return 0;
    }
    if (mode == "production") {
        measureProduction(field);
        return 0;
    }
    if (mode == "direct" || mode == "automatic") {
        measureMethod(field, mode == "direct" ? GravityMethod::Direct : GravityMethod::Automatic, deformed);
        return 0;
    }
    const double widthMeters = cellWidthMeters(cellsPerAxis);
    const auto original = compareMethods(field, widthMeters, deformed);
    if (!deformed) {
        const auto reference = refinedReference(*matter->fields, widthMeters);
        checkProbe(reference.probe, checked(gravityAt(field, probeMeters)), 1e-10);
        checkCubes(reference, original, widthMeters);
        if (mode == "verify") {
            verify(cellsPerAxis, shape, matter, original, reference);
        }
    }
    return 0;
} catch (const std::exception& error) {
    std::cerr << "Gravity scaling study failed: " << error.what() << '\n';
    return 1;
}
} // namespace derivean::simulation::test::gravityScaling
