# [[[PROTOTYPE]]]

# For user doc see the file docs/src/ProbablyCorrect.md

# DESIGN/MAINTAINER DOC

# THIS CODE IS NOT THREADSAFE;
#   the macro @record_probably_correct_step should be made threadsafe.

# We use the following global variables:
#   GLOBAL_register_of_probably_correct_families::Vector{Symbol}
#   -  a list of symbols: each symbol corresponds to a
#      family of functions which offer a probably correct mode

#   GLOBAL_active_probably_correct_families::Vector{Symbol}
#   -  a list of symbols: each symbol corresponds to a
#      family of functions for which probably correct mode is enabled

#   GLOBAL_log_of_probably_correct_steps::Vector{ProbablyCorrectStepInfo}
#   -  contains a record of probably correct steps executed
#   -  must be cleared explicitly

#   GLOBAL_max_size_log_probably_correct::Int
#   - upper limit for length of GLOBAL_log_of_probably_correct_steps


# The values of the global variables should be accessed or
# changed only via the relevant setter/getter functions:

#  setters/getters for GLOBAL_active_probably_correct_families
#  -  get_probably_correct_mode(family::Symbol)
#     Returns `true` iff probably correct mode is enabled for family  `family`
#  -  set_probably_correct_mode(family::Symbol, b::Bool)
#     Enable probably correct mode for family `family` if `b` is `true`,
#     otherwise disable probably correct mode for that family.
#     Returns new value of GLOBAL_register_of_probably_correct_families.
#  -  set_probably_correct_mode(b::Bool)
#     enable/disable probably correct mode for all families.

# setter/getter for GLOBAL_log_of_probably_correct_steps
#  -  probably_correct_steps_clear()    [[clears the vector/log]]
#  -  probably_correct_steps_get()      [[value of the log]
#  -  @record_probably_correct_step(fn_name, argv, result)
#     append a new probably correct step to the log
#     [[does nothing if the length limit has been reached]]



# Global stuff for the "probably correct" prototype.

# Initialization (fairly KISS):
GLOBAL_register_of_probably_correct_families::Vector{Symbol} = Symbol[]   # see add_probably_correct_familiy below
GLOBAL_active_probably_correct_families::Vector{Symbol} = Symbol[]


@doc raw"""
    add_probably_correct_family(family::Symbol)

**EXPERIMENTAL FEATURE**
This registers the name `family` as a name for a function family having probably correct variants.
It would normally be called in the initialization of the package.
"""
function add_probably_correct_family(family::Symbol)
  !(family in GLOBAL_register_of_probably_correct_families) && push!(GLOBAL_register_of_probably_correct_families, family)
  return nothing
end


@doc raw"""
    get_active_probably_correct_families()

**EXPERIMENTAL FEATURE**
Returns a list of symbols for function families which are currently in probably correct mode.
"""
function get_active_probably_correct_families()
  global GLOBAL_active_probably_correct_families
  return deepcopy(GLOBAL_active_probably_correct_families)
end


@doc raw"""
    set_probably_correct_mode(b::Bool = true)
    set_probably_correct_mode(family::Symbol, b::Bool = true)

**EXPERIMENTAL FEATURE**
Enable/Disable probably correct mode: globally (1st version), for the given family (2nd version).
The mode is enabled when `b == true`, and disabled otherwise.  The value returned is
a list of symbols of those families for which probably correct mode is enabled.
"""
function set_probably_correct_mode end

# Activate (or deactivate) **all** probably correct function families
function set_probably_correct_mode(b::Bool = true)
  global GLOBAL_register_of_probably_correct_families
  global GLOBAL_active_probably_correct_families
  if !b
    GLOBAL_active_probably_correct_families = Symbol[]
  else
    GLOBAL_active_probably_correct_families = deepcopy(GLOBAL_register_of_probably_correct_families)
  end
  return deepcopy(GLOBAL_active_probably_correct_families)
end

function set_probably_correct_mode(family::Symbol, b::Bool = true)
  global GLOBAL_register_of_probably_correct_families
  global GLOBAL_active_probably_correct_families
  @req (family in GLOBAL_register_of_probably_correct_families)  "Unregistered function family ID"
  posn = findfirst(==(family), GLOBAL_active_probably_correct_families)
  if b
    isnothing(posn) && push!(GLOBAL_active_probably_correct_families, family)
  else
    !isnothing(posn) && deleteat!(GLOBAL_active_probably_correct_families, posn)
  end
  return deepcopy(GLOBAL_active_probably_correct_families)  ## or just nothing?
end

@doc raw"""
    get_probably_correct_mode(family::Symbol)

**EXPERIMENTAL FEATURE**
Return `true` iff probably correct mode is enabled for family `family`.
"""
function get_probably_correct_mode(family::Symbol)
  global GLOBAL_register_of_probably_correct_families
  global GLOBAL_active_probably_correct_families
  @req (family in GLOBAL_register_of_probably_correct_families)  "Unregistered function family ID"
  return (family in GLOBAL_active_probably_correct_families)
end



# Global variable GLOBAL_log_of_probably_correct_steps is just a vector
# of ProbablyCorrectStepInfo structs
# (KISS goodbye) The struct now contains several fields, but the prototype
# currently uses only some of them.
struct ProbablyCorrectStepInfo
  fn_name::Symbol
  source_location::Tuple{String,Int}
  argv::Tuple
  result::Any  # either simple value or a tuple
  stack::Vector{Union{Ptr{Nothing}, Base.InterpreterIP}}

  #  CALLED ONLY BY macro record_probably_correct_step (see below)
  function ProbablyCorrectStepInfo(fn_name::Symbol,
                                   source_location::Tuple{String,Int},
                                   argv::Tuple,
                                   result::Any,
                                   stack)
    return new(fn_name, source_location, argv, result, stack)
  end
end

# KISS for now:
function Base.show(io::IO, info::ProbablyCorrectStepInfo)
  print(io, "ProbablyCorrectStepInfo(fn_name=$(info.fn_name), argv=$(info.argv))")
end


GLOBAL_log_of_probably_correct_steps::Vector{ProbablyCorrectStepInfo} = ProbablyCorrectStepInfo[]
GLOBAL_max_size_log_probably_correct::Int = 20  #set this to 1 if you just want to know whether any "only probably correct" result was generated [[BUG: not currently user-settable]]
const GLOBAL_EmptyStackTrace = Union{Ptr{Nothing}, Base.InterpreterIP}[]


@doc raw"""
    probably_correct_steps_clear()

**EXPERIMENTAL FEATURE**
Clear the log of probably correct steps.
"""
function probably_correct_steps_clear()
  global GLOBAL_log_of_probably_correct_steps
  empty!(GLOBAL_log_of_probably_correct_steps)
  return nothing
end


@doc raw"""
    probably_correct_steps_get()

**EXPERIMENTAL FEATURE**
Return the log of probably correct steps.
"""
function probably_correct_steps_get()
  global GLOBAL_log_of_probably_correct_steps
  return deepcopy(GLOBAL_log_of_probably_correct_steps)
end


# Use macro record_probably_correct_step in code which wants to record a potentially probably correct step
# The macro uses the following global variables:
#   AbstractAlgebra.GLOBAL_log_of_probably_correct_steps
#   AbstractAlgebra.GLOBAL_max_size_log_probably_correct

macro record_probably_correct_step(fn_name#=::Symbol=#, argv#=::Tuple=#, result#=::Any=#)
  SourceLine = __source__.line
  SourceFile = string(__source__.file)  # In Julia 1.13 there will be @__FUNCTION__ (I have julia 1.10)
  return :(
    if length(AbstractAlgebra.GLOBAL_log_of_probably_correct_steps) < GLOBAL_max_size_log_probably_correct

      push!(AbstractAlgebra.GLOBAL_log_of_probably_correct_steps,
            AbstractAlgebra.ProbablyCorrectStepInfo($(esc(fn_name)),
                                                    ($(esc(SourceFile)), $(esc(SourceLine))),
                                                    $(esc(argv)),
                                                    $(esc(result)),
                                                    AbstractAlgebra.GLOBAL_EmptyStackTrace))
    end
  )  # end of quoted part
end
