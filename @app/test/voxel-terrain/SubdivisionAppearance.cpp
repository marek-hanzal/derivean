#include "voxel-terrain/SubdivisionAppearance.hpp"

#include "voxel-terrain/ControlMaterial.hpp"
#include "voxel-terrain/SubdivisionMatter.hpp"
#include "voxel-terrain/TerrainImage.hpp"

#include "thermodynamics/constant/ComponentKeys.hpp"
#include "voxel-collision/service/AcquireJoltLibrary.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-material/fn/ProjectVoxelMaterial.hpp"
#include "voxel-render/constant/VoxelTextureLayout.hpp"
#include "voxel-render/fn/PrepareVoxelTerrain.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <format>
#include <numbers>
#include <numeric>
#include <span>

namespace derivean::application::test::voxelTerrain {
namespace {
namespace grid = engine::voxelGrid;
namespace collision = engine::voxelCollision;
constexpr double edgeMeters = grid::VoxelEdgeMeters;
constexpr double expectedAreaSquareMeters = 6 * edgeMeters * edgeMeters;
constexpr world::Vector3Double centerMeters{edgeMeters / 2, edgeMeters / 2, edgeMeters / 2};
constexpr grid::VoxelIndex voxelIndex{};
constexpr grid::VoxelBox controlBox{{-1, -1, -1}, {2, 2, 2}};
constexpr render::VoxelLighting light{600000, {0, -std::numbers::sqrt2 / 2, std::numbers::sqrt2 / 2}};
constexpr render::VoxelLighting darkness{0, {0, -1, 0}, 10000};

struct SubdivisionScene {
    render::VoxelMaterial material;
    Terrain terrain;
};

void checkBoundary(const grid::GeometryView& geometry) {
    struct BoundaryRay {
        world::Vector3Double outward;
        grid::VoxelFace face;
    };

    constexpr std::array rays{
        BoundaryRay{{-1, 0, 0}, grid::VoxelFace::negativeX}, BoundaryRay{{1, 0, 0}, grid::VoxelFace::positiveX},
        BoundaryRay{{0, -1, 0}, grid::VoxelFace::negativeY}, BoundaryRay{{0, 1, 0}, grid::VoxelFace::positiveY},
        BoundaryRay{{0, 0, -1}, grid::VoxelFace::negativeZ}, BoundaryRay{{0, 0, 1}, grid::VoxelFace::positiveZ}};
    const auto snapshot = checked(
        collision::CollisionSnapshot::build(collision::acquireJoltLibrary(), std::array{geometry}, grid::VoxelIndex{}));
    for (const auto& [outward, face] : rays) {
        const auto start = world::addVectors(centerMeters, world::scaleVector(outward, edgeMeters));
        const auto boundary = snapshot->castRay(start, centerMeters);
        require(boundary.status == collision::CollisionStatus::hit && boundary.contact &&
                    boundary.contact->voxel == voxelIndex && boundary.contact->face == face &&
                    !boundary.contact->hasVerifiedSupport,
                "Jolt matter boundary changed face or supplied unverified support");
        // The dyadic segment, voxel coordinates and half-segment hit are exactly representable in Jolt.
        const auto expected = world::addVectors(centerMeters, world::scaleVector(outward, edgeMeters / 2));
        require(boundary.contact->positionMeters == expected && boundary.contact->distanceMeters == edgeMeters / 2,
                std::format("Jolt voxel boundary expected ({}, {}, {}) m at {} m, got ({}, {}, {}) m at {} m",
                            expected.coordinateX, expected.coordinateY, expected.coordinateZ, edgeMeters / 2,
                            boundary.contact->positionMeters.coordinateX, boundary.contact->positionMeters.coordinateY,
                            boundary.contact->positionMeters.coordinateZ, boundary.contact->distanceMeters));
        require(snapshot->castRay(start, centerMeters, collision::CollisionSurface::verifiedSupport).status ==
                    collision::CollisionStatus::clear,
                "subdivision control unexpectedly supplied a support surface");
    }
    require(snapshot->castRay({edgeMeters * 1.5, -edgeMeters / 2, centerMeters.coordinateZ},
                              {edgeMeters * 1.5, edgeMeters * 1.5, centerMeters.coordinateZ})
                    .status == collision::CollisionStatus::clear,
            "Jolt did not confirm a clear path through the covered empty neighboring voxel");
}

SubdivisionScene prepareSubdivision(const world::MatterView& matter, std::span<const double> expectedShares) {
    const auto input = readMaterial(matter);
    const auto geometry = checked(grid::buildGeometry(matter, controlBox));
    const auto* voxel = grid::findVoxel(*geometry, voxelIndex);
    require(voxel && geometry->voxels.size() == 1, "subdivision control must occupy exactly voxel (0, 0, 0)");
    const auto patches = grid::exposedContributions(*geometry, *voxel);
    std::vector<double> areaBySlab(expectedShares.size());
    for (const auto& patch : patches) {
        areaBySlab.at(patch.point / subdivisionOwnersPerBox) += patch.areaSquareMeters;
    }
    const double areaSquareMeters = std::accumulate(areaBySlab.begin(), areaBySlab.end(), 0.0);
    // The slab height rounds to binary64. Allow 10⁻¹³ of the total area for
    // clipping and summing the exterior patches.
    constexpr double shareTolerance = 1e-13;
    requireNear(areaSquareMeters, expectedAreaSquareMeters, shareTolerance * expectedAreaSquareMeters,
                "S01 exposed area (m²)");
    for (std::size_t slab = 0; slab < expectedShares.size(); ++slab) {
        requireNear(areaBySlab[slab] / areaSquareMeters, expectedShares[slab], shareTolerance,
                    std::format("S01 exposed area share for slab {}", slab));
    }

    checkBoundary(geometry);
    const auto appearance = checked(render::projectVoxelMaterial(*geometry, *voxel, *input.column));
    require(appearance && appearance->component == simulation::thermodynamics::ironComponent,
            "control voxel lost its projected S04 iron");
    auto terrain = checked(render::prepareVoxelTerrain(std::array{geometry}, *input.column));
    require(terrain->faces.size() == 6 &&
                std::ranges::all_of(terrain->faces,
                                    [](const auto& face) {
                                        return face.faceAndMaterial >> render::VoxelFaceBits == 0;
                                    }),
            "exactly one texture must serve all six exposed planes");
    require(terrain->materialTexels.size() >= render::TexelsPerVoxelMaterial * render::ChannelsPerVoxelTexel,
            "prepared GPU atlas has too few channels for one voxel material");
    require(std::ranges::equal(appearance->texture.reflectanceAndRoughness,
                               std::span(terrain->materialTexels).first<4>()) &&
                std::ranges::equal(appearance->texture.emissionAndGloss,
                                   std::span(terrain->materialTexels).subspan<4, 4>()),
            "prepared GPU texels differ from the projected S04 texture");
    return {*appearance, std::move(terrain)};
}

void requireSameGeometry(const SubdivisionScene& first, const SubdivisionScene& second) {
    require(first.terrain->origin == second.terrain->origin &&
                std::ranges::equal(first.terrain->faces, second.terrain->faces,
                                   [](const auto& firstFace, const auto& secondFace) {
                                       return firstFace.lowerCornerMeters == secondFace.lowerCornerMeters &&
                                              firstFace.faceAndMaterial == secondFace.faceAndMaterial;
                                   }),
            "the prepared voxel faces changed");
}

void requireSameOptics(const SubdivisionScene& first, const SubdivisionScene& second) {
    requireSameGeometry(first, second);
    require(first.material.texture == second.material.texture &&
                first.material.textureIdentifier == second.material.textureIdentifier &&
                first.terrain->materialTexels == second.terrain->materialTexels,
            std::format("subdivision optics differ at {:.17g} and {:.17g} K (source {} vs {})",
                        first.material.temperatureKelvin, second.material.temperatureKelvin, first.material.sourcePoint,
                        second.material.sourcePoint));
}

} // namespace

void checkSubdivisionAppearance(render::device::GraphicsDevice& graphics) {
    const auto start = std::chrono::steady_clock::now();
    const auto matter = makeSubdivisionMatter();
    constexpr std::array originalShares{0.6, 0.4};
    constexpr std::array dividedShares{0.4, 0.3, 0.3};
    const auto original = prepareSubdivision(matter.original, originalShares);
    const auto divided = prepareSubdivision(matter.divided, dividedShares);
    const auto heated = prepareSubdivision(matter.heated, dividedShares);
    const auto originalRestored = restoreSubdivisionMatter(matter.original);
    const auto dividedRestored = restoreSubdivisionMatter(matter.divided);
    const auto heatedRestored = restoreSubdivisionMatter(matter.heated);
    const auto originalAfter = prepareSubdivision(originalRestored.matter, originalShares);
    const auto dividedAfter = prepareSubdivision(dividedRestored.matter, dividedShares);
    const auto heatedAfter = prepareSubdivision(heatedRestored.matter, dividedShares);

    requireNear(original.material.temperatureKelvin, 1900, 0.01, "selected warm iron (K)");
    require(original.material.sourcePoint < subdivisionOwnersPerBox &&
                divided.material.sourcePoint >= subdivisionOwnersPerBox &&
                dividedAfter.material.sourcePoint == divided.material.sourcePoint,
            "the warm source must win and change index across the subdivision");
    requireSameOptics(original, divided);
    requireSameOptics(original, originalAfter);
    requireSameOptics(original, dividedAfter);
    requireSameOptics(heated, heatedAfter);
    requireSameGeometry(original, heated);
    require(heated.material.temperatureKelvin > original.material.temperatureKelvin + 20 &&
                heated.material.texture.emissionAndGloss[0] > original.material.texture.emissionAndGloss[0],
            "added energy must raise the recovered S04 temperature and emission");

    const auto projection = controlProjection(centerMeters, 0.375, std::numbers::pi / 8);
    const auto originalImage = draw(graphics, original.terrain, projection, light);
    const auto dividedImage = draw(graphics, dividedAfter.terrain, projection, light);
    require(pixelAt(originalImage, projection, centerMeters) != pixel(originalImage, 0, 0),
            "lit control voxel is missing from the GPU image");
    requireSameImage(originalImage, draw(graphics, divided.terrain, projection, light));
    requireSameImage(originalImage, draw(graphics, originalAfter.terrain, projection, light));
    requireSameImage(originalImage, dividedImage);
    saveImage(originalImage, "subdivision-original", graphics);
    saveImage(dividedImage, "subdivision-restored", graphics);

    const auto originalNight = draw(graphics, original.terrain, projection, darkness);
    const auto heatedNight = draw(graphics, heatedAfter.terrain, projection, darkness);
    requireSameImage(originalNight, draw(graphics, divided.terrain, projection, darkness));
    requireSameImage(originalNight, draw(graphics, originalAfter.terrain, projection, darkness));
    requireSameImage(originalNight, draw(graphics, dividedAfter.terrain, projection, darkness));
    requireSameImage(heatedNight, draw(graphics, heated.terrain, projection, darkness));
    const auto originalColor = pixelAt(originalNight, projection, centerMeters);
    const auto heatedColor = pixelAt(heatedNight, projection, centerMeters);
    require(heatedColor[0] > originalColor[0] && heatedColor != pixel(heatedNight, 0, 0),
            "the GPU did not show increased red thermal emission");
    saveImage(heatedNight, "subdivision-heated-restored-night", graphics);
    const auto elapsed = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
    std::printf("[voxel-terrain] 60/40 → 30+30/40 | source %u → %u | v2 %zu/%zu/%zu B | "
                "S01 area %.9f m² | S04 %.9f → %.9f K | red emission %.6f → %.6f W/(m² sr) | "
                "red pixel %d → %d | %.3f ms\n",
                original.material.sourcePoint, divided.material.sourcePoint, originalRestored.archiveBytes,
                dividedRestored.archiveBytes, heatedRestored.archiveBytes, expectedAreaSquareMeters,
                original.material.temperatureKelvin, heated.material.temperatureKelvin,
                original.material.texture.emissionAndGloss[0], heated.material.texture.emissionAndGloss[0],
                originalColor[0], heatedColor[0], elapsed);
}

} // namespace derivean::application::test::voxelTerrain
