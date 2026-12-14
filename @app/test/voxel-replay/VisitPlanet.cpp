#include "VisitPlanet.hpp"
#include "AdaptiveProjection.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "planet-restart/FieldEvidence.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-control/StreamChecks.hpp"
#include "voxel-material/fn/ProjectVoxelMaterial.hpp"
#include "voxel-stream/fn/RegionCoordinates.hpp"
#include "voxel-stream/fn/Source.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include <cstdio>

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
    require(std::ranges::contains(exposedContributions(geometry, voxel), appearance->sourcePoint,
                                  &ExposedContribution::point) &&
                appearance->temperatureKelvin == material.at(appearance->sourcePoint).temperatureKelvin,
            "texture did not use an exposed owner and its committed S04 temperature");
    evidence.field("texture.temperature", "K", appearance->temperatureKelvin);
    evidence.field("texture.liquidVolumeFraction", "fraction", appearance->liquidVolumeFraction);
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

void observePick(FieldEvidence& evidence, const voxelView::Projection& projection, const voxelStream::Frame& frame) {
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
    const auto entry = std::ranges::find_if(frame.regions, [&](const auto& region) {
        return containsVoxel(region.product->geometry->box, hit.voxel);
    });
    require(entry != frame.regions.end(), "the collision pick is outside the projected regions");
    const auto& geometry = *entry->product->geometry;
    checkVoxelSeam(geometry, hit);

    // Production has no verified support indices. An uncovered segment is not evidence of a clear support ray.
    const auto end = world::addVectors(ray.originMeters, world::scaleVector(ray.direction, ray.maximumDistanceMeters));
    const auto support =
        frame.collision->castRay(ray.originMeters, end, voxelCollision::CollisionSurface::verifiedSupport);
    require(!hit.hasVerifiedSupport && support.status == voxelCollision::CollisionStatus::clear && !support.contact,
            "expected a covered support miss on the production matter ray");
    evidence.field("pick.support", "status", static_cast<int>(support.status));

    // The true S01 crossing and the digital face are distinct measurements on the same ray.
    const auto surface = checked(world::readSurfaceRay(frame.source.matter, ray.originMeters, ray.direction));
    require(surface.fields == geometry.matter->fields && !surface.crossings.empty() &&
                surface.crossings.front().entering &&
                surface.crossings.front().distanceMeters <= ray.maximumDistanceMeters,
            "the voxel ray did not enter the current S01 surface within the viewport");
    const auto& crossing = surface.crossings.front();
    const auto trace = checked(world::sampleMaterialField(*surface.fields, crossing.point, crossing.positionMeters));
    require(trace.velocityMetersPerSecond.has_value(), "no S01 velocity on the occupied side of the surface");
    evidence.vector("surface.velocity", "m/s", *trace.velocityMetersPerSecond);
    evidence.vector("surface.position", "m", crossing.positionMeters);
    evidence.field("surface.distance", "m", crossing.distanceMeters);
    evidence.field("surface.owner", "point", crossing.point);
    evidence.field("surface.temperature", "K", frame.source.material->at(crossing.point).temperatureKelvin);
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

planetView::Selection selectSite(const planetView::Source& planet, Site site) {
    const planetView::View globe{.longitudeRadians = 0,
                                 .latitudeRadians = site == Site::northPole ? std::numbers::pi / 2 : 0};
    return checked(planetView::pick(planet, globe, 1, 0.5, 0.5));
}

voxelView::View siteCamera(const planetRun::Snapshot& snapshot, Site site) {
    const planetView::Source planet{snapshot};
    return checked(voxelView::makeView(planet, selectSite(planet, site)));
}
} // namespace

world::Vector3Double siteSurface(const planetRun::Snapshot& snapshot, Site site) {
    return siteCamera(snapshot, site).surfaceMeters;
}

void reportSurfaceMotion(const planetRun::Snapshot& initial, const planetRun::Snapshot& moving) {
    // Reuse the initial globe ray in planet coordinates. A recentered camera can follow a different line.
    for (const auto site : {Site::referenceMeridian, Site::northPole}) {
        const auto start = selectSite(planetView::Source{initial}, site);
        require(start.surfaceRay.has_value(), "the original globe pick is missing its ray");
        const auto& ray = *start.surfaceRay;
        const auto end = checked(world::readSurfaceRay(moving.sample->matter, ray.originMeters, ray.direction));
        require(!end.crossings.empty() && end.crossings.front().entering, "the fixed globe ray missed moving matter");
        const auto& position = end.crossings.front().positionMeters;
        const auto displacement = world::subtractVectors(position, start.positionMeters);
        const auto outwardMeters = -world::computeDotProduct(displacement, ray.direction);
        std::printf("%s s | %s | fixed ray S01 XYZ (%.17g, %.17g, %.17g) m | outward change %.17g m\n",
                    moving.sample->time.elapsedSeconds.str().c_str(),
                    site == Site::northPole ? "north pole" : "reference meridian", position.coordinateX,
                    position.coordinateY, position.coordinateZ, outwardMeters);
    }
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
    const auto detailRegion = voxelStream::regionContaining(world::volumeCentroid(supports.back()));
    require(detailRegion &&
                !std::ranges::contains(frame->regions, *detailRegion, &voxelStream::RegionEntry::coordinate),
            "the last material owner probed by the replay must remain outside the streamed site");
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
    observePick(evidence, projection, *frame);
    evidence.finish();
    stream.deactivate();
    require(!stream.read(), "the stream still has a published frame after leaving the site");
}
} // namespace derivean::engine::test::voxelReplay
