#pragma once

float computeCurvatureDropMeters(float eastMeters, float northMeters, float planetRadiusMeters) {
    const float distanceSquaredMeters = eastMeters * eastMeters + northMeters * northMeters;
    return (distanceSquaredMeters / (2.0 * planetRadiusMeters)) *
           (1.0 - distanceSquaredMeters / (12.0 * planetRadiusMeters * planetRadiusMeters));
}
