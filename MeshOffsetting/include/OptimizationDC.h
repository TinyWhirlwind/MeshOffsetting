#pragma once

class CMeshO;

namespace meshoffsetting
{
    class NarrowBandSDF;

    class OptimizationDC
    {
    public:
        static void Reconstruct(const NarrowBandSDF& field, CMeshO& output);

    private:
        class Rules;
    };
}
