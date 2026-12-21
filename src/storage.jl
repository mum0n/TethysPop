# `import`, not `using`: Tethys exports `load_dataset`, which is also the
# assessment loader exported by StatisticalCatchAtAge. Importing only the module
# keeps this name unambiguous for `export load_dataset` in TethysPop.
import Tethys

"""
    resolve_output_path(path::AbstractString) -> String

Resolves relative output paths beneath the shared Tethys lakehouse `TethysPop`
namespace via `Tethys.lakehouse_dir("TethysPop")`. Absolute paths are returned as
normalized explicit overrides. Relative paths that traverse above or resolve directly
to the namespace root raise an `ArgumentError`.

# Inputs
- `path`: Relative or absolute destination path string.

# Outputs
- Normalized absolute filesystem path string inside the lakehouse or explicit target.
"""
function resolve_output_path(path::AbstractString)::String
    value = strip(String(path))
    isempty(value) && throw(ArgumentError("output path cannot be empty"))
    isabspath(value) && return normpath(value)

    namespace = Tethys.lakehouse_dir("TethysPop")
    resolved = normpath(joinpath(namespace, value))
    relative = relpath(resolved, namespace)
    components = split(replace(relative, '\\' => '/'), '/')
    if relative == "." || relative == ".." || first(components) == ".."
        throw(ArgumentError(
            "relative output path must remain inside $(namespace): $(path)"
        ))
    end
    return resolved
end

_lakehouse_root()::String = Tethys.lakehouse_dir()

function _resolve_zarr_output_path(path::AbstractString)::String
    resolved = resolve_output_path(path)
    return endswith(lowercase(resolved), ".zarr") ? resolved : resolved * ".zarr"
end
