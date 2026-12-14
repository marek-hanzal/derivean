#pragma once

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::application::test::voxelTerrain {

void checkSlope(render::device::GraphicsDevice& graphics);
void checkOverhang(render::device::GraphicsDevice& graphics);
void checkInclinedLayer(render::device::GraphicsDevice& graphics);
void checkMaterialAppearance(render::device::GraphicsDevice& graphics);
void checkPublishedRevision(render::device::GraphicsDevice& graphics);

} // namespace derivean::application::test::voxelTerrain
