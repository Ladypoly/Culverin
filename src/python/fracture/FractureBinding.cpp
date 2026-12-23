#include "fracture/FractureBinding.hpp"

#include "bindings/BufferView.hpp"
#include "bindings/ModuleState.hpp"
#include "bindings/PythonSupport.hpp"
#include "bindings/ThreadState.hpp"
#include "fracture/Fracture.hpp"

#include <cstring>
#include <vector>

namespace CPH::Python {
namespace {

// Copied while the lock is held: another thread may write to the buffer during the cut.
template <typename T>
[[nodiscard]] bool Read(PyObject *source, std::size_t per_item, const char *message,
                        std::vector<T> &out) {
    const auto view = BufferView::Acquire(source);
    if (!view || !view->RequireMultipleOf(per_item * sizeof(T), message)) {
        return false;
    }
    out.resize(view->SizeBytes() / sizeof(T));
    if (!out.empty()) {
        std::memcpy(out.data(), view->Bytes().data(), out.size() * sizeof(T));
    }
    return true;
}

[[nodiscard]] bool Store(PyObject *dict, const char *key, PyObject *value) {
    if (value == nullptr) {
        return false;
    }
    const int failed = PyDict_SetItemString(dict, key, value);
    Py_DECREF(value);
    return failed == 0;
}

template <typename T>
[[nodiscard]] bool Store(PyObject *dict, const char *key, const std::vector<T> &values) {
    return Store(dict, key,
                 PyBytes_FromStringAndSize(reinterpret_cast<const char *>(values.data()),
                                           static_cast<Py_ssize_t>(values.size() * sizeof(T))));
}

} // namespace

PyObject *ModuleFracture(PyObject *self, PyObject *const *args, Py_ssize_t nargsf,
                         PyObject *kwnames) {
    PyObject *vertices  = nullptr;
    PyObject *triangles = nullptr;
    PyObject *seeds     = nullptr;
    FractureInput input;
    input.weld      = 1e-5;
    uint64_t random = 0;

    const ModuleState *state = GetModuleState(self);
    if (state == nullptr) {
        PyErr_SetString(PyExc_RuntimeError, "module is not initialized");
        return nullptr;
    }
    const ParseResult parsed = state->parsers->fracture.Parse(
        args, PyVectorcall_NARGS(nargsf), kwnames, vertices, triangles, input.pieces, random,
        input.findParts, seeds, input.thickness, input.weld, input.minVolume, input.hullPoints,
        input.threads, input.fillHoles);
    if (!parsed) {
        RaiseParseError(parsed.error());
        return nullptr;
    }

    std::vector<double> points;
    std::vector<std::int32_t> corners;
    std::vector<double> at;
    if (!Read(vertices, 3, "vertices must be packed float64 x, y, z", points) ||
        !Read(triangles, 3, "triangles must be packed int32 triples", corners) ||
        (seeds != nullptr && seeds != Py_None &&
         !Read(seeds, 3, "seeds must be packed float64 x, y, z", at))) {
        return nullptr;
    }
    input.vertices      = points.data();
    input.vertexCount   = points.size() / 3;
    input.triangles     = corners.data();
    input.triangleCount = corners.size() / 3;
    input.seeds         = at.data();
    input.seedCount     = at.size() / 3;
    input.random        = random;

    FractureResult result;
    const char *error = nullptr;
    {
        const AllowThreads allow;
        error = Fracture(input, result);
    }
    if (error != nullptr) {
        PyErr_SetString(PyExc_ValueError, error);
        return nullptr;
    }

    PyObject *dict = PyDict_New();
    if (dict == nullptr) {
        return nullptr;
    }
    if (Store(dict, "shard_vertex", result.shardVertex) &&
        Store(dict, "shard_face", result.shardFace) &&
        Store(dict, "shard_hull", result.shardHull) && Store(dict, "vertices", result.vertices) &&
        Store(dict, "face_start", result.faceStart) &&
        Store(dict, "face_source", result.faceSource) && Store(dict, "corners", result.corners) &&
        Store(dict, "weights", result.weights) && Store(dict, "hull", result.hull) &&
        Store(dict, "volume", result.volume) && Store(dict, "center", result.center) &&
        Store(dict, "part", result.part) && Store(dict, "bond_shards", result.bondShards) &&
        Store(dict, "bond_kind", result.bondKind) && Store(dict, "bond_area", result.bondArea) &&
        Store(dict, "bond_center", result.bondCenter) &&
        Store(dict, "bond_normal", result.bondNormal) &&
        Store(dict, "solid_parts", PyLong_FromLong(result.solidParts)) &&
        Store(dict, "open_parts", PyLong_FromLong(result.openParts))) {
        return dict;
    }
    Py_DECREF(dict);
    return nullptr;
}

} // namespace CPH::Python
