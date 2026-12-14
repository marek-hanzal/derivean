#pragma once
#include "camera/schema/FlightView.hpp"
#include "flight-coverage/schema/FlightCoverageRectangle.hpp"

namespace derivean::render {
struct FlightCoveragePlan {
    engine::camera::FlightView view{};
    std::vector<FlightCoverageRectangle> rectangles;
    // Row-major tile indices relative to view.viewport. History is spatial support only.
    std::vector<std::size_t> currentTiles;
    std::vector<std::size_t> departedTiles;
    std::vector<std::size_t> nativeExcludedTiles;
    std::vector<std::size_t> budgetExcludedTiles;
    // Current region indices with unexamined leaves. Their entire projected bounds
    // are excluded from publication. Other tiles retain independent proofs.
    std::vector<std::size_t> unscannedRegions;
    bool budgetExceeded = false;
    bool selectionLimited = false;
    bool incompleteScan = false;
    std::size_t sourceTriangles = 0;
    std::size_t nativeBounds = 0;
    std::size_t tileVisits = 0;
    std::size_t triangleTilePairs = 0;
    std::size_t regionDraws = 0;
    std::size_t triangleDraws = 0;
    std::size_t samples = 0;
    bool operator==(const FlightCoveragePlan&) const = default;
};
} // namespace derivean::render
