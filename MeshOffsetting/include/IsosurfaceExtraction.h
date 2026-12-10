#pragma once

#include <memory>

class CMeshO;

namespace meshoffsetting
{
    class NarrowBandSDF;
    struct IsosurfaceExtractionImpl;

    class IsosurfaceExtraction
    {
    public:
        explicit IsosurfaceExtraction(const NarrowBandSDF& field);
        ~IsosurfaceExtraction();

        IsosurfaceExtraction(const IsosurfaceExtraction&) = delete;
        IsosurfaceExtraction& operator=(const IsosurfaceExtraction&) = delete;

        void ReconstructDualContouring(CMeshO& output) const;
        void ReconstructSurfaceNets(CMeshO& output) const;

    private:
        std::unique_ptr<IsosurfaceExtractionImpl> _impl;
    };
}
