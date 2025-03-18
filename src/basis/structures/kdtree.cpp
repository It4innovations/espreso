
#include "kdtree.h"
#include "esinfo/envinfo.h"
#include "esinfo/eslog.h"

#include <cmath>
#include <algorithm>
#include <map>
#include <numeric>
#include <cstdio>
#include <functional>
#include <utility>

using namespace espreso;

KDTree::KDTree(const std::vector<Point> &coordinates, size_t bucketsize)
: coordinates(coordinates)
{
    if (coordinates.size()) {
        min = coordinates.front();
        max = coordinates.front();
        for (size_t i = 1; i < coordinates.size(); ++i) {
            min.x = std::min(coordinates[i].x, min.x);
            min.y = std::min(coordinates[i].y, min.y);
            min.z = std::min(coordinates[i].z, min.z);
            max.x = std::max(coordinates[i].x, max.x);
            max.y = std::max(coordinates[i].y, max.y);
            max.z = std::max(coordinates[i].z, max.z);
        }
    }
    build(bucketsize);
}

KDTree::KDTree(const std::vector<Point> &coordinates, Point &min, Point &max)
: coordinates(coordinates), min(min), max(max)
{
    build();
}

static size_t _get(const KDTree &tree, const Point &point, double eps, size_t si, size_t begin, size_t end)
{
    if (si < tree.splitters.size()) {
        size_t left = tree.permutation.size(), right = tree.permutation.size();
        if (point[tree.splitters[si].d] < tree.splitters[si].value + eps) {
            left = _get(tree, point, eps, 2 * si, begin, tree.splitters[si].index);
        }
        if (tree.splitters[si].value - eps < point[tree.splitters[si].d]) {
            right = _get(tree, point, eps, 2 * si + 1, tree.splitters[si].index, end);
        }
        if (left < tree.permutation.size() && right < tree.permutation.size()) {
            if ((tree.coordinates[left] - point).pow() < (tree.coordinates[right] - point).pow()) {
                return left;
            } else {
                return right;
            }
        }
        if (left < tree.permutation.size()) {
            return left;
        }
        if (right < tree.permutation.size()) {
            return right;
        }
    } else {
        for (size_t p = begin; p < end; ++p) {
            if ((tree.coordinates[tree.permutation[p]] - point).length() < eps) {
                return tree.permutation[p];
            }
        }
    }
    return tree.permutation.size(); // point does not exist
}

size_t KDTree::get(const Point &point, double eps) const
{
    return _get(*this, point, 1e-6, 1, 0, permutation.size());
};

static std::pair<size_t, double> _getClosest(const KDTree &tree, const Point &point, size_t closest, size_t si, size_t begin, size_t end)
{
    if (si < tree.splitters.size()) {
        if (point[tree.splitters[si].d] < tree.splitters[si].value) {
            auto left = _getClosest(tree, point, closest, 2 * si, begin, tree.splitters[si].index), right = left;
            if (tree.splitters[si].value <= point[tree.splitters[si].d] + left.second) {
                right = _getClosest(tree, point, closest, 2 * si + 1, tree.splitters[si].index, end);
            }
            return left.second < right.second ? left : right;
        } else {
            auto right = _getClosest(tree, point, closest, 2 * si + 1, tree.splitters[si].index, end), left = right;
            if (point[tree.splitters[si].d] < tree.splitters[si].value + right.second) {
                left = _getClosest(tree, point, closest, 2 * si, begin, tree.splitters[si].index);
            }
            return left.second < right.second ? left : right;
        }
    } else {
        double pow = (tree.coordinates[closest] - point).pow();
        for (size_t p = begin; p < end; ++p) {
            if ((tree.coordinates[tree.permutation[p]] - point).pow() < pow) {
                closest = tree.permutation[p];
                pow = (tree.coordinates[tree.permutation[p]] - point).pow();
            }
        }
        return std::make_pair(closest, pow);
    }
}

std::pair<size_t, double> KDTree::getClosest(const Point &point) const
{
    auto closest = _getClosest(*this, point, 0, 1, 0, permutation.size());
    closest.second = std::sqrt(closest.second);
    return closest;
};

static size_t _getLine(const KDTree &tree, const Point &point, std::map<size_t, std::vector<size_t> > &buckets, double minRange, double maxRange, size_t mult, size_t si, size_t begin, size_t end)
{
    double minPow = minRange * minRange, maxPow = maxRange * maxRange;
    if (si < tree.splitters.size()) {
        if (point[tree.splitters[si].d] < tree.splitters[si].value + maxRange) {
            size_t ret = _getLine(tree, point, buckets, minRange, maxRange, mult, 2 * si, begin, tree.splitters[si].index);
            if (ret != tree.permutation.size()) {
                return ret;
            }
        }
        if (tree.splitters[si].value - maxRange < point[tree.splitters[si].d]) {
            size_t ret = _getLine(tree, point, buckets, minRange, maxRange, mult, 2 * si + 1, tree.splitters[si].index, end);
            if (ret != tree.permutation.size()) {
                return ret;
            }
        }
    } else {
        for (size_t p = begin; p < end; ++p) {
            size_t node = tree.permutation[p];
            double pow = (tree.coordinates[node] - point).pow();
            if (minPow - 1e-8 <= pow && pow < maxPow) {
                size_t b = std::round(mult * pow);
                size_t pair = tree.permutation.size();
                auto it = buckets.find(b);
                auto prev = it, next = it;
                if (prev != buckets.begin() && (--prev)->first + 1 == it->first) {
                    for (size_t i = 0; pair == tree.permutation.size() && i < prev->second.size(); ++i) {
                        Point c = (tree.coordinates[node] + tree.coordinates[prev->second[i]]) / 2;
                        if ((c - point).pow() < 1e-6) {
                            pair = prev->second[i];
                        }
                    }
                }
                if (next != buckets.end() && it->first + 1 == (++next)->first) {
                    for (size_t i = 0; pair == tree.permutation.size() && i < next->second.size(); ++i) {
                        Point c = (tree.coordinates[node] + tree.coordinates[next->second[i]]) / 2;
                        if ((c - point).pow() < 1e-6) {
                            pair = next->second[i];
                        }
                    }
                }
                if (it != buckets.end()) {
                    for (size_t i = 0; pair == tree.permutation.size() && i < it->second.size(); ++i) {
                        Point c = (tree.coordinates[node] + tree.coordinates[it->second[i]]) / 2;
                        if ((c - point).pow() < 1e-6) {
                            pair = it->second[i];
                        }
                    }
                }
                if (pair != tree.permutation.size()) {
//                    Point c = (tree.coordinates[node] + tree.coordinates[pair]) / 2;
//                    printf("PAIR %.15e\n", (c - point).pow());
                    buckets[0] = { node, pair };
                    return 0;
                } else {
//                    printf("PUSH %3lu  %.3f %.3f\n", node, tree.coordinates[node].x, tree.coordinates[node].y);
                    buckets[b].push_back(node);
                }
            }
        }
    }
    return tree.permutation.size();
}

std::array<size_t, 2> KDTree::getLineFromCenter(const Point &p, double minRange, double maxRange) const
{
    std::map<size_t, std::vector<size_t> > buckets;
    size_t mult = std::numeric_limits<size_t>::max() / std::max(2.0, 2 * size.pow()) / 1e6;

    size_t ret = _getLine(*this, p, buckets, minRange, maxRange, mult, 1, 0, permutation.size());
    if (ret != permutation.size()) {
        return std::array<size_t, 2>{ buckets[ret][0], buckets[ret][1] };
    } else {
        return std::array<size_t, 2>{ permutation.size(), permutation.size() };
    }
}

static void _getEquidistantPoints(const KDTree &tree, const Point &point, std::map<size_t, std::vector<size_t> > &buckets, double minRange, double maxRange, size_t mult, size_t si, size_t begin, size_t end)
{
    double minPow = minRange * minRange, maxPow = maxRange * maxRange;
    if (si < tree.splitters.size()) {
        if (point[tree.splitters[si].d] < tree.splitters[si].value + maxRange) {
            _getEquidistantPoints(tree, point, buckets, minRange, maxRange, mult, 2 * si, begin, tree.splitters[si].index);
        }
        if (tree.splitters[si].value - maxRange < point[tree.splitters[si].d]) {
            _getEquidistantPoints(tree, point, buckets, minRange, maxRange, mult, 2 * si + 1, tree.splitters[si].index, end);
        }
    } else {
        for (size_t p = begin; p < end; ++p) {
            size_t node = tree.permutation[p];
            double pow = (tree.coordinates[node] - point).pow();
            if (minPow - 1e-8 <= pow && pow < maxPow) {
                size_t b = std::round(mult * pow), bl = std::round(mult * pow - 1e-6), bu = std::round(mult * pow + 1e-6);
                buckets[b].push_back(node);
                if (bl != b) { buckets[bl].push_back(node); }
                if (bu != b) { buckets[bu].push_back(node); }
            }
        }
    }
}

std::vector<size_t> KDTree::getEquidistantPoints(const Point &p, double minRange, double maxRange, std::function<bool(const std::vector<size_t>&)> guard) const
{
    std::map<size_t, std::vector<size_t> > buckets;
    size_t mult = std::numeric_limits<size_t>::max() / std::max(2.0, 2 * size.pow()) / 1e6;

    _getEquidistantPoints(*this, p, buckets, minRange, maxRange, mult, 1, 0, permutation.size());
    for (auto it = buckets.begin(); it != buckets.end(); ++it) {
        if (guard(it->second)) {
            return it->second;
        }
    }
    return std::vector<size_t>{};
}

void KDTree::build(size_t bucketsize)
{
    auto compxyz = [&] (esint i, esint j) {
        if (coordinates[i].x == coordinates[j].x) {
            if (coordinates[i].y == coordinates[j].y) {
                return coordinates[i].z < coordinates[j].z;
            }
            return coordinates[i].y < coordinates[j].y;
        }
        return coordinates[i].x < coordinates[j].x;
    };

    size = max - min;
    permutation.resize(coordinates.size());
    std::iota(permutation.begin(), permutation.end(), 0);
    levels = coordinates.size() < bucketsize ? 0 : std::floor(std::log2(coordinates.size() / bucketsize));
    splitters.resize(std::exp2(levels));

    Point box = size; // uniform division (denoted by the level)
    for (esint ll = 0, intervals = 1; ll < levels; ++ll, intervals *= 2) {
        int splitter = box.x < box.y ? box.y < box.z ? 2 : 1 : box.x < box.z ? 2 : 0;
        box[splitter] /= 2;

        if(ll + 1 == levels){
            this->leaf_intervals.resize(intervals);
        }

        #pragma omp parallel for
        for (esint i = 0; i < intervals; ++i) {
            esint index = std::exp2(ll) + i;
            esint begin = this->begin(index);
            esint end = this->end(index);

            if(ll + 1 == levels){
                this->leaf_intervals[i].begin = begin;
                this->leaf_intervals[i].end = end;
            }

            splitters[index].d = splitter;
            splitters[index].index = begin + (end - begin) / 2;
            

            std::nth_element(permutation.begin() + begin, permutation.begin() + splitters[index].index, permutation.begin() + end, [&] (esint i, esint j) {
                return coordinates[i][splitters[index].d] < coordinates[j][splitters[index].d];
            });
            if (end - begin) {
                splitters[index].value = coordinates[permutation[splitters[index].index]][splitters[index].d];
            }
            while ( // move to the last coordinate with the same value as mid
                    splitters[index].index + 1 < end &&
                    coordinates[permutation[splitters[index].index]][splitters[index].d] == coordinates[permutation[splitters[index].index + 1]][splitters[index].d]) {
                ++splitters[index].index;
            }
            for (esint c = splitters[index].index + 2; c < end; ++c) { // there can be another in the rest of array
                if (coordinates[permutation[splitters[index].index]][splitters[index].d] == coordinates[permutation[c]][splitters[index].d]) {
                    std::swap(permutation[++splitters[index].index], permutation[c--]);
                }
            }
            splitters[index].index = std::min(splitters[index].index + 1, end);
            if (ll + 1 == levels) {
                std::sort(permutation.begin() + begin, permutation.begin() + splitters[index].index, compxyz);
                std::sort(permutation.begin() + splitters[index].index, permutation.begin() + end, compxyz);
            }
        }
    }
    if (levels == 0) {
        std::sort(permutation.begin(), permutation.end(), compxyz);
    }
}
