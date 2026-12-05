# ------------------------------------------------------------------------------------
# Config: strict, typed accessors for user-level configuration files.
#
# Every model, solver, prior, penalty, and decision-table parameter used by this
# package is read from a TOML configuration file through these accessors. Missing
# keys raise an error naming the key and the file, so a configuration file states
# the complete set of parameters it controls without silent fallbacks to values
# compiled into the source.
# ------------------------------------------------------------------------------------

"""
    TethysPop.Config

Typed configuration accessors re-exported from `Tethys.Config` for parsing and
validating TOML model configuration files.
"""
module Config

using ..Tethys.Config: require_key, require_section, parse_file,
    load_float, load_int, load_bool, load_reals, load_ints,
    positive, non_negative, unit_range_ok

export require_key, require_section, parse_file

end # module Config
