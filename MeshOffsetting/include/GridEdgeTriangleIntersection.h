#pragma once

#include "FCPWClosestPointQuery.h"
#include "CMeshO.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>

namespace meshoffsetting::detail
{
    // A non-overlapping sum of doubles. Float coordinates and their products
    // of up to three factors are within the exponent range of double.
    class ExactSum
    {
    public:
        void Add(double value)
        {
            if (value == 0)
                return;

            std::size_t count = 0;
            for (std::size_t i = 0; i < _size; ++i)
            {
                const double part = _parts[i];
                const double sum = value + part;
                const double partInSum = sum - value;
                const double error = (value - (sum - partInSum)) + (part - partInSum);
                if (error != 0)
                    _parts[count++] = error;
                value = sum;
            }
            if (value != 0)
                _parts[count++] = value;
            _size = count;
        }

        void AddScaled(const ExactSum& sum, double scale)
        {
            for (std::size_t i = 0; i < sum._size; ++i)
            {
                const double part = sum._parts[i];
                const double product = part * scale;
                Add(std::fma(part, scale, -product));
                Add(product);
            }
        }

        int Sign() const
        {
            if (_size == 0)
                return 0;
            return _parts[_size - 1] < 0 ? -1 : 1;
        }

        double Estimate() const
        {
            double value = 0;
            for (std::size_t i = 0; i < _size; ++i)
                value += _parts[i];
            return value;
        }

    private:
        // Three six-term weights, scaled twice per residual and once for its tolerance.
        std::array<double, 108> _parts{};
        std::size_t _size = 0;
    };

    inline ExactSum ProjectedWeight(const Point3m& point, const Point3m& a, const Point3m& b, int u, int v)
    {
        // Each product of two input floats is exact in double.
        ExactSum weight;
        weight.Add(static_cast<double>(a[u]) * b[v]);
        weight.Add(static_cast<double>(b[u]) * point[v]);
        weight.Add(static_cast<double>(point[u]) * a[v]);
        weight.Add(-static_cast<double>(a[v]) * b[u]);
        weight.Add(-static_cast<double>(b[v]) * point[u]);
        weight.Add(-static_cast<double>(point[v]) * a[u]);
        return weight;
    }

    inline bool IntersectGridEdgeWithTriangle(const Point3m& start, const Point3m& end, int axis,
        const CFaceO& face, Scalarm tolerance, Point3m& intersection, ClosestFeature& feature)
    {
        static_assert(std::numeric_limits<Scalarm>::is_iec559 && std::numeric_limits<Scalarm>::digits == 24);
        for (int dim = 0; dim < 3; ++dim)
        {
            const Scalarm a = face.P(0)[dim];
            const Scalarm b = face.P(1)[dim];
            const Scalarm c = face.P(2)[dim];
            const auto [lo, hi] = std::minmax({a, b, c});
            if (hi < start[dim] || end[dim] < lo ||
                !std::isfinite(a) || !std::isfinite(b) || !std::isfinite(c))
                return false;
        }

        const int u = (axis + 1) % 3;
        const int v = (axis + 2) % 3;
        const std::array weights{
            ProjectedWeight(start, face.P(1), face.P(2), u, v),
            ProjectedWeight(start, face.P(2), face.P(0), u, v),
            ProjectedWeight(start, face.P(0), face.P(1), u, v)};
        const int a = weights[0].Sign();
        const int b = weights[1].Sign();
        const int c = weights[2].Sign();
        const bool positive = a > 0 || b > 0 || c > 0;
        const bool negative = a < 0 || b < 0 || c < 0;
        if (positive == negative)
            return false; // Outside the projection, or the projection has zero area.

        ExactSum area, height;
        for (int i = 0; i < 3; ++i)
        {
            area.AddScaled(weights[i], 1.0);
            height.AddScaled(weights[i], face.P(i)[axis]);
        }
        const auto residualAt = [&](Scalarm coordinate)
        {
            ExactSum residual = height;
            residual.AddScaled(area, -static_cast<double>(coordinate));
            return residual;
        };
        const int orientation = positive ? 1 : -1;
        if (residualAt(start[axis]).Sign() * orientation < 0 ||
            residualAt(end[axis]).Sign() * orientation > 0)
            return false;

        const auto coordinate = std::clamp(static_cast<Scalarm>(height.Estimate() / area.Estimate()),
            start[axis], end[axis]);
        ExactSum error = residualAt(coordinate);
        const int sign = error.Sign();
        error.AddScaled(area, -sign * orientation * static_cast<double>(tolerance));
        if (sign != 0 && error.Sign() == sign)
            return false;

        intersection = start;
        intersection[axis] = coordinate;
        if (b == 0 && c == 0) feature = ClosestFeature::VertexA;
        else if (a == 0 && c == 0) feature = ClosestFeature::VertexB;
        else if (a == 0 && b == 0) feature = ClosestFeature::VertexC;
        else if (c == 0) feature = ClosestFeature::EdgeAB;
        else if (a == 0) feature = ClosestFeature::EdgeBC;
        else if (b == 0) feature = ClosestFeature::EdgeCA;
        else feature = ClosestFeature::Face;
        return true;
    }
}
