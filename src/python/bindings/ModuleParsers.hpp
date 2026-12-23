#pragma once

#include "bindings/parsing/Parser.hpp"

namespace CPH::Python {

struct ModuleParsers {
    ParserCatalog catalog{};

    Parser<"DumpSchema", Arg<"path", const char *, false>> dumpSchema{catalog};
    Parser<"Fracture", Arg<"vertices", PyObject *, true>, Arg<"triangles", PyObject *, true>,
           Arg<"pieces", int>, Arg<"random", uint64_t>, Arg<"find_parts", bool>,
           Arg<"seeds", PyObject *>, Arg<"thickness", double>, Arg<"weld", double>,
           Arg<"min_volume", double>, Arg<"hull_points", int>, Arg<"threads", int>,
           Arg<"fill_holes", bool>>
        fracture{catalog};
};

} // namespace CPH::Python
