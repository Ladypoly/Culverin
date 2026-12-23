#pragma once

#include <Python.h>

namespace CPH::Python {

/// fracture(vertices, triangles, ...) -> dict. See the stub for the arguments.
[[nodiscard]] PyObject *ModuleFracture(PyObject *self, PyObject *const *args, Py_ssize_t nargsf,
                                       PyObject *kwnames);

} // namespace CPH::Python
