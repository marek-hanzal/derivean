#include "section/fn/OrthographicFrame.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"

namespace derivean::render {
std::expected<OrthographicFrame, std::string> orthographicFrame(const OrthographicView& view, SDL_Rect viewport) {
    const auto towardCamera = world::normalizeVector(view.towardCamera);
    const auto right = world::normalizeVector(world::orientedAreaVector(view.up, view.towardCamera));
    const auto up = world::computeCrossProduct(towardCamera, right);
    if (!world::finitePosition(view.centerMeters) || !world::finitePosition(up) ||
        !(world::computeVectorLength(up) > 0) || viewport.w <= 0 || viewport.h <= 0 || !(view.heightMeters > 0) ||
        !std::isfinite(view.heightMeters) || !(view.depthMeters > 0) || !std::isfinite(view.depthMeters)) {
        return std::unexpected("expected an orthographic frame with independent axes and finite positive dimensions");
    }
    const auto horizontal = world::scaleVector(right, (2.0 * viewport.h / viewport.w) / view.heightMeters);
    const auto vertical = world::scaleVector(up, 2 / view.heightMeters);
    const auto depth = world::scaleVector(towardCamera, 1 / view.depthMeters);

    if (!world::finitePosition(horizontal) || !world::finitePosition(vertical) || !world::finitePosition(depth)) {
        return std::unexpected("orthographic frame scale exceeds representable coordinates");
    }
    return OrthographicFrame{towardCamera, horizontal, vertical, depth};
}
} // namespace derivean::render
