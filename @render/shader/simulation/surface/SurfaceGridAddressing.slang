#pragma once

static const uint kDomainDimension = 512u;
static const uint kCellsPerDomain = 512u * 512u;

uint computeCellFlatIndex(uint domainIndex, uint eastIndex, uint northIndex) {
    return domainIndex * kCellsPerDomain + northIndex * kDomainDimension + eastIndex;
}
