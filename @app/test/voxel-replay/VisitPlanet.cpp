#include "VisitPlanet.hpp"
#include "AdaptiveProjection.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "planet-restart/FieldEvidence.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-control/StreamChecks.hpp"
#include "voxel-material/fn/ProjectVoxelMaterial.hpp"
#include "voxel-stream/fn/RegionCoordinates.hpp"
#include "voxel-stream/fn/Source.hpp"
#include "voxel-view/fn/VoxelView.hpp"

namespace derivean::engine::test::voxelReplay {
namespace {
using namespace voxelGrid;
using planetChecks::accept;
using planetChecks::checked;
using planetRestart::FieldEvidence;

void observeAppearance(FieldEvidence& evidence, const Geometry& geometry, const Voxel& voxel,
                       const planetRun::MaterialColumn& material) {
    const auto appearance = checked(render::projectVoxelMaterial(geometry, voxel, material));
    require(appearance.has_value() == (voxel.exposedFaces != 0), "visible voxel and texture assignment disagree");
    if (!appearance) {
        return;
    }
    evidence.field("texture.identifier", "identifier", appearance->textureIdentifier);
    evidence.field("texture.component", "key", appearance->component);
    evidence.field("texture.sourcePoint", "point", appearance->sourcePoint);
    constexpr std::array reflectanceNames{"texture.reflectance.red", "texture.reflectance.green",
                                          "texture.reflectance.blue", "texture.roughness"};
    constexpr std::array emissionNames{"texture.emission.red", "texture.emission.green", "texture.emission.blue",
                                       "texture.gloss"};
    for (std::size_t channel = 0; channel < reflectanceNames.size(); ++channel) {
        evidence.field(reflectanceNames[channel], "unitless", appearance->texture.reflectanceAndRoughness[channel]);
        evidence.field(emissionNames[channel], channel < 3 ? "W/(m² sr)" : "unitless",
                       appearance->texture.emissionAndGloss[channel]);
    }
}

void observeCoordinate(FieldEvidence& evidence, VoxelIndex index, const Geometry& geometry,
                       const planetRun::MaterialColumn& material) {
    evidence.field("voxel.X", "index", index.coordinateX);
    evidence.field("voxel.Y", "index", index.coordinateY);
    evidence.field("voxel.Z", "index", index.coordinateZ);
    const auto* voxel = findVoxel(geometry, index);
    evidence.field("voxel.occupied", "boolean", voxel != nullptr);
    if (!voxel) {
        return;
    }
    evidence.field("voxel.exposedFaces", "mask", voxel->exposedFaces);
    const auto volume = volumeContributions(geometry, *voxel);
    evidence.field("voxel.volumeSources", "count", volume.size());
    for (const auto& source : volume) {
        evidence.field("voxel.source.point", "point", source.point);
        evidence.field("voxel.source.volume", "m³", source.occupiedCubicMeters);
        evidence.field("voxel.source.fraction", "share", source.fractionOfPoint);
    }
    const auto exposed = exposedContributions(geometry, *voxel);
    evidence.field("voxel.exposedSources", "count", exposed.size());
    for (const auto& source : exposed) {
        evidence.field("voxel.exposure.point", "point", source.point);
        evidence.field("voxel.exposure.area", "m²", source.areaSquareMeters);
    }
    observeAppearance(evidence, geometry, *voxel, material);
}

void observeFrame(FieldEvidence& evidence, const voxelStream::Frame& frame) {
    std::vector<GeometryView> regions;
    for (const auto& entry : frame.regions) {
        require(entry.status == voxelStream::RegionStatus::ready && entry.product && entry.product->geometry &&
                    entry.product->geometry->matter == frame.source.matter,
                "a region was not ready on the same committed sample as the frame");
        regions.push_back(entry.product->geometry);
    }
    std::ranges::sort(regions, {}, [](const auto& region) {
        return region->box.lower;
    });
    evidence.field("regions", "count", regions.size());
    for (const auto& region : regions) {
        evidence.member = 0;
        const auto [lower, upper] = region->box;
        for (auto layer = lower.coordinateZ; layer < upper.coordinateZ; ++layer) {
            for (auto row = lower.coordinateY; row < upper.coordinateY; ++row) {
                for (auto column = lower.coordinateX; column < upper.coordinateX; ++column) {
                    observeCoordinate(evidence, {column, row, layer}, *region, *frame.source.material);
                    ++evidence.member;
                }
            }
        }
        ++evidence.region;
    }
}

VoxelIndex observePick(FieldEvidence& evidence, const voxelView::Projection& projection,
                       const voxelStream::Frame& frame) {
    const auto ray = checked(voxelView::pixelRay(projection, 160, 160));
    const auto pick = voxelView::pick(ray, frame.collision.get());
    const auto& reading = pick.matter;
    require(reading.status == voxelCollision::CollisionStatus::hit && reading.contact,
            "the center ray missed the requested planetary terrain");
    const auto& hit = *reading.contact;
    evidence.field("pick.voxel.X", "index", hit.voxel.coordinateX);
    evidence.field("pick.voxel.Y", "index", hit.voxel.coordinateY);
    evidence.field("pick.voxel.Z", "index", hit.voxel.coordinateZ);
    evidence.field("pick.face", "face", static_cast<int>(hit.face));
    evidence.field("pick.distance", "m", hit.distanceMeters);
    evidence.vector("pick.position", "m", hit.positionMeters);
    require(!hit.hasVerifiedSupport, "the production projection asserted verified support");
    return hit.voxel;
}

voxelStream::RegionStream::FrameHandle requestView(voxelStream::RegionStream& stream, const voxelStream::Source& source,
                                                   const voxelView::Projection& projection, world::Vector3Double focus,
                                                   std::uint64_t selection) {
    const auto coordinates = checked(voxelStream::regionsCovering(voxelView::visibleBounds(projection), focus));
    accept(stream.request(source, selection, coordinates));
    const auto frame = voxelControl::readyFrame(stream, source, selection);
    require(frame->regions.size() == coordinates.size() &&
                std::ranges::all_of(coordinates,
                                    [&](auto coordinate) {
                                        return std::ranges::contains(frame->regions, coordinate,
                                                                     &voxelStream::RegionEntry::coordinate);
                                    }),
            "the published frame did not cover exactly the requested region coordinates");
    return frame;
}
} // namespace

namespace {
voxelView::View siteCamera(const planetRun::Snapshot& snapshot, Site site) {
    const planetView::Source planet{snapshot.sample->matter, snapshot.material, snapshot.mechanics, snapshot.reference};
    const planetView::View globe{.longitudeRadians = 0,
                                 .latitudeRadians = site == Site::northPole ? std::numbers::pi / 2 : 0};
    const auto selection = checked(planetView::pick(planet, globe, 1, 0.5, 0.5));
    return checked(voxelView::makeView(planet, selection));
}
} // namespace

world::Vector3Double siteSurface(const planetRun::Snapshot& snapshot, Site site) {
    return siteCamera(snapshot, site).surfaceMeters;
}

void visitPlanet(const std::filesystem::path& directory, const std::shared_ptr<const planetRun::Snapshot>& snapshot,
                 voxelStream::RegionStream& stream, Site site, std::uint64_t selection, Visit visit) {
    auto camera = siteCamera(*snapshot, site);
    camera = checked(voxelView::zoom(camera, 8));
    const auto projection = checked(voxelView::project(camera, 321, 321));
    const auto source = voxelStream::sourceFrom(snapshot);
    require(source.has_value(), "visit source is missing the committed S01 or S04 snapshot");
    auto frame = requestView(stream, *source, projection, camera.surfaceMeters, selection);
    const auto& supports = source->matter->fields->extents;
    if (supports.size() > snapshot->initialPointCount) {
        const auto detailRegion = voxelStream::regionContaining(world::volumeCentroid(supports.back()));
        require(detailRegion &&
                    !std::ranges::contains(frame->regions, *detailRegion, &voxelStream::RegionEntry::coordinate),
                "the appended owner probed by the whole-planet replay must remain outside the streamed site");
    }
    if (visit == Visit::compareAfterZoom) {
        const auto wideProjection = checked(voxelView::project(checked(voxelView::zoom(camera, 1.0 / 16)), 321, 321));
        const auto wideFrame = requestView(stream, *source, wideProjection, camera.surfaceMeters, selection);
        require(wideFrame->regions.size() > frame->regions.size(), "the wide view must expand the streamed region set");
        frame = requestView(stream, *source, projection, camera.surfaceMeters, selection);
    }
    const auto filename = site == Site::northPole ? "north-pole.voxels" : "reference-meridian.voxels";
    FieldEvidence evidence{directory / filename, visit == Visit::record};
    evidence.vector("camera.surface", "m", camera.surfaceMeters);
    observeFrame(evidence, *frame);
    const auto picked = observePick(evidence, projection, *frame);
    if (visit == Visit::record) {
        const auto entry = std::ranges::find_if(frame->regions, [&](const auto& region) {
            return containsVoxel(region.product->geometry->box, picked);
        });
        require(entry != frame->regions.end(), "the collision pick is outside the projected regions");
        checkVoxelSeam(*entry->product->geometry, picked);
    }
    evidence.finish();
    stream.deactivate();
    require(!stream.read(), "the stream still has a published frame after leaving the site");
}
} // namespace derivean::engine::test::voxelReplay
