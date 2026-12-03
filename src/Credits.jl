# Credits: record on demand which software and papers a computation uses.
module Credits

# JULIA_1_10: Julia 1.10 has no Base.ScopedValues. The package ScopedValues.jl
# is a backport for Julia 1.10; on Julia ≥ 1.11 it only re-exports
# Base.ScopedValues. To drop Julia 1.10:
#   1. Remove all code marked JULIA_1_10 (`grep -rn JULIA_1_10`).
#   2. Here, use `using Base.ScopedValues: ScopedValue, @with`.
#   3. Remove ScopedValues from Project.toml.
using ScopedValues: ScopedValue, @with

export Credit, @credit, @collect_credits, read_credits

"""
    Credit(name, doi)

Software or a paper to cite, with a name for printing, for example
"Authors: Title", and its DOI. Define each credit once, as a `const`.
Two credits are equal only if they are the same object.
"""
mutable struct Credit
  const name::String
  const doi::String
end

"""
Result of `@collect_credits`. `cred[c]` maps each location of `@credit c` to its
number of hits (`mode = :count`) or to 1. `cred.traces` maps each location to the
stack trace of its first hit (`mode = :trace`).
"""
struct CreditCollection
  mode::Symbol
  sites::Dict{Credit, Dict{Symbol, Int}}
  traces::Dict{Symbol, Vector{Base.StackFrame}}
  running::Threads.Atomic{Bool}
end

function CreditCollection(mode::Symbol)
  mode in (:first, :count, :trace) || throw(ArgumentError("mode must be :first, :count or :trace"))
  return CreditCollection(mode, Dict{Credit, Dict{Symbol, Int}}(), Dict{Symbol, Vector{Base.StackFrame}}(),
                          Threads.Atomic{Bool}(true))
end

Base.keys(cred::CreditCollection) = keys(cred.sites)
Base.getindex(cred::CreditCollection, c::Credit) = cred.sites[c]
Base.isempty(cred::CreditCollection) = isempty(cred.sites)

# The collections of all running `@collect_credits`, or `nothing`.
# A task inherits this value from the task that starts it.
const COLLECTIONS = ScopedValue{Union{Nothing, Vector{CreditCollection}}}(nothing)

# Guards all access to collections: tasks on several threads can record into
# the same collection.
const LOCK = ReentrantLock()

const THIS_FILE = Symbol(@__FILE__)

# The number of running `@collect_credits`, and a counter that changes whenever
# one starts or ends.
const ACTIVE = Threads.Atomic{Int}(0)
const EPOCH = Threads.Atomic{Int}(0)

# One per `@credit`. `seen = (epoch, c)`: the only running collection recorded
# the hit of `c` at this site, and since then no collection started or ended.
# Then a later hit has nothing to record: its task either belongs to this
# collection or to none.
mutable struct Site
  const name::Symbol
  @atomic seen::Any
end

function record_credit(c::Credit, site::Site)
  seen = @atomic site.seen
  seen isa Tuple{Int, Credit} && seen[1] == EPOCH[] && seen[2] === c && return
  epoch = EPOCH[]
  cols = COLLECTIONS[]
  cols === nothing && return
  for col in cols
    record!(col, c, site.name)
  end
  if ACTIVE[] == 1 && length(cols) == 1 && cols[1].running[] && cols[1].mode !== :count
    @atomic site.seen = (epoch, c)
  end
  return
end

function record!(col::CreditCollection, c::Credit, site::Symbol)
  first_hit = @lock LOCK begin
    sites = get!(Dict{Symbol, Int}, col.sites, c)
    n = get(sites, site, 0)
    (n == 0 || col.mode === :count) && (sites[site] = n + 1)
    n == 0
  end
  if first_hit && col.mode === :trace
    trace = stacktrace(backtrace())   # slow, so outside of the lock
    # from the hit down to `@collect_credits`
    i = something(findlast(f -> f.func === :record_credit, trace), 0) + 1
    j = something(findnext(f -> f.file === THIS_FILE ||
                                 basename(String(f.file)) == "ScopedValues.jl",   # JULIA_1_10
                           trace, i), length(trace) + 1) - 1
    j = min(j, something(findnext(f -> f.func === Symbol("top-level scope"), trace, i), j))
    @lock LOCK get!(col.traces, site, trace[i:j])
  end
  return
end

"""
    @credit C

Record a hit of `C::Credit` if a `@collect_credits` runs. Otherwise do nothing,
and do not evaluate `C`.
"""
macro credit(c)
  # not the absolute path: it differs between machines and names the home directory
  file = basename(String(something(__source__.file, :none)))
  site = Site(Symbol("$(__module__) at $file:$(__source__.line)"), nothing)
  return :(ACTIVE[] == 0 || record_credit($(esc(c)), $site); nothing)
end

"""
    read_credits(file) -> Dict{Symbol, Credit}

The credits for the entries of the BibTeX file `file` that have a DOI, by their key.
The name of a credit is "Authors: Title", with the last names of the authors and
the title without braces, or the key if the entry has no title.
Reads only the lines `@type{key,` and the fields `author`, `title` and `doi`,
with values in `{...}` or `"..."`.
"""
function read_credits(file::AbstractString)
  credits = Dict{Symbol, Credit}()
  for entry in split(read(file, String), r"^@"m)
    key = match(r"^\w+\s*\{\s*([^,\s]+)\s*,", entry)
    doi = bibtex_field(entry, "doi")
    (key === nothing || doi === nothing) && continue
    title = bibtex_field(entry, "title")
    authors = bibtex_field(entry, "author")
    name = title === nothing ? key[1] :
           authors === nothing ? title :
           join(last_name.(split(authors, r"\s+and\s+")), ", ") * ": " * title
    credits[Symbol(key[1])] = Credit(clean(name), clean(doi))
  end
  return credits
end

# The value of the field `name` of a BibTeX entry, without the outer braces or quotes.
function bibtex_field(entry::AbstractString, name::String)
  m = match(Regex("(?:^|[\\s,])$name\\s*=\\s*(?:(\\{(?:[^{}]|(?1))*\\})|\"([^\"]*)\")", "i"), entry)
  m === nothing && return nothing
  return m[1] === nothing ? m[2] : chop(m[1]; head = 1, tail = 1)
end

# "Kemper, Gregor" and "Gregor Kemper" give "Kemper", "{The Sage Developers}" stays.
function last_name(author::AbstractString)
  author = strip(author)
  startswith(author, '{') && endswith(author, '}') && return author
  return occursin(',', author) ? first(split(author, ',')) : last(split(author))
end

clean(s::AbstractString) = replace(strip(replace(s, r"[{}]" => "")), r"\s+" => " ")

# JULIA_1_10: remove the last paragraph of this docstring
"""
    cred = @collect_credits [mode = :first] expr

Evaluate `expr` and return the credits it hits, as a `CreditCollection`.
- `mode = :first`: record the locations of the hits.
- `mode = :count`: also count the hits.
- `mode = :trace`: also record the stack trace of the first hit at each location.
Assignments in `expr` stay visible: `@collect_credits r = f()` sets `r`.
Enclosing `@collect_credits` also receive the hits, each in its own mode.

On Julia 1.10, hits inside `with_logger`, for example in `@test_logs`, are not
recorded.
"""
macro collect_credits(args...)
  ex = last(args)
  mode = :(:first)
  for a in args[1:end-1]
    Meta.isexpr(a, :(=)) && a.args[1] === :mode || throw(ArgumentError("expected `mode = ...`, got `$a`"))
    mode = a.args[2]
  end
  # `@with` and `:tryfinally`, not `with(() -> ex, ...)` and `try`: no new
  # scope, so assignments stay visible
  run = :(@with COLLECTIONS => push!(copy(something(COLLECTIONS[], CreditCollection[])), col) $(esc(ex)))
  return quote
    col = CreditCollection($(esc(mode)))
    Threads.atomic_add!(ACTIVE, 1)
    Threads.atomic_add!(EPOCH, 1)
    $(Expr(:tryfinally, run, :(stop!(col))))
    finish(col)
  end
end

function stop!(col::CreditCollection)
  col.running[] = false
  Threads.atomic_add!(EPOCH, 1)
  Threads.atomic_sub!(ACTIVE, 1)
end

# A copy: tasks started in `expr` can still run and record into `col`.
finish(col::CreditCollection) = @lock LOCK CreditCollection(
  col.mode, Dict(c => copy(sites) for (c, sites) in col.sites), copy(col.traces), Threads.Atomic{Bool}(false))

function Base.show(io::IO, ::MIME"text/plain", cred::CreditCollection)
  print(io, "Credits (mode = :", cred.mode, ")")
  for c in sort!(collect(keys(cred)); by = c -> c.name)
    print(io, "\n  ", c.name, " (doi:", c.doi, ")")
    for (site, n) in sort!(collect(cred[c]))
      print(io, "\n    ", site, cred.mode === :count ? ": $n hits" : "")
      for f in get(cred.traces, site, Base.StackFrame[])
        print(io, "\n      ", f)
      end
    end
  end
end

end # module Credits
