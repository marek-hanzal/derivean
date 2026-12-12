#pragma once
#include "world-contact/schema/ContactWindow.hpp"
#include "world-contact/schema/SurfaceMeasure.hpp"
#include "world-volume/schema/VolumeAddress.hpp"
#include "world-voxel/fn/FacePolygonOperations.hpp"
#include "world-voxel/fn/Measure.hpp"

namespace derivean::world::intersection {

ContactWindow cellWindow(const WorldGrid& grid, const MetricCube& cube, VolumeAddress root);
CutPlane cellPlane(const WorldGrid& grid, const MetricCube& cube, VolumeAddress root, unsigned side);
FacePolygon section(const ContactWindow& window, const MetricCube& cube, CutPlane wall);
void restrictWindow(ContactWindow& window, CutPlane plane);
double windowVolume(const ContactWindow& window, const MetricCube& cube);
SurfaceMeasure planeArea(const ContactWindow& window, const MetricCube& cube, CutPlane wall);
SurfaceMeasure capArea(const ContactWindow& window, const MetricCube& cube, const RadialCut& cut);

SurfaceMeasure carriedArea(const ContactWindow& window, const MetricCube& cube, const CarriedCut& cut);

} // namespace derivean::world::intersection
