###############################################################################
#
#   MPoly.jl : sparse distributed multivariate polynomials over rings
#
###############################################################################

###############################################################################
#
#   Data type and parent object methods
#
###############################################################################

base_ring_type(::Type{<:MPolyRing{T}}) where T<:RingElement = parent_type(T)

coefficient_ring_type(T::Type{<:MPolyRing}) = base_ring_type(T)
coefficient_ring(R::MPolyRing) = base_ring(R)

@doc raw"""
    mpoly_type(::Type{T}) where T<:RingElement
    mpoly_type(::T) where T<:RingElement
    mpoly_type(::Type{S}) where S<:Ring
    mpoly_type(::S) where S<:Ring

Return the type of a (multivariate) polynomial whose coefficients have type `T` or
type `elem_type(S)`.
The type of the corresponding polynomial ring can be found via [`mpoly_ring_type`](@ref).

For univariate polynomials see [`poly_type`](@ref).

# Implementation

This function is already defined for generic multivariate polynomials (namely `Generic.MPoly{T}`),
so _needs to be defined only for_ special polynomial rings, _e.g._ those defined by
a C implementation.

# Examples
```jldoctest
julia> mpoly_type(AbstractAlgebra.ZZ(1))
AbstractAlgebra.Generic.MPoly{BigInt}

julia> mpoly_type(elem_type(AbstractAlgebra.ZZ))
AbstractAlgebra.Generic.MPoly{BigInt}

julia> mpoly_type(AbstractAlgebra.ZZ)
AbstractAlgebra.Generic.MPoly{BigInt}

julia> mpoly_type(typeof(AbstractAlgebra.ZZ))
AbstractAlgebra.Generic.MPoly{BigInt}
```
"""
mpoly_type

mpoly_type(::Type{T}) where T<:RingElement = Generic.MPoly{T}
mpoly_type(::Type{S}) where S<:Ring = mpoly_type(elem_type(S))
mpoly_type(x) = mpoly_type(typeof(x)) # to stop this method from eternally recursing on itself, we better add ...
mpoly_type(::Type{T}) where T = throw(ArgumentError("Type `$T` must be subtype of `RingElement`."))
mpoly_type(T::Type{Union{}}) = throw(MethodError(mpoly_type, (T,)))

@doc raw"""
    mpoly_ring_type(::Type{T}) where T<:RingElement
    mpoly_ring_type(::T) where T<:RingElement
    mpoly_ring_type(::Type{S}) where S<:Ring
    mpoly_ring_type(::S) where S<:Ring

Return the type of the parent of a (multivariate) polynomial whose coefficients
have type `T` or type `elem_type(S)`.
The type of the polynomials themselves can be found via [`mpoly_type`](@ref).

For univariate polynomials see [`poly_ring_type`](@ref).

# Implementation 

This function is already defined for generic multivariate polynomials (namely `Generic.MPoly{T}`),
so _needs to be defined only for_ special polynomial rings, _e.g._ those defined by
a C implementation.


# Examples
```jldoctest
julia> mpoly_ring_type(AbstractAlgebra.ZZ(1))
AbstractAlgebra.Generic.MPolyRing{BigInt}

julia> mpoly_ring_type(elem_type(AbstractAlgebra.ZZ))
AbstractAlgebra.Generic.MPolyRing{BigInt}

julia> mpoly_ring_type(AbstractAlgebra.ZZ)
AbstractAlgebra.Generic.MPolyRing{BigInt}

julia> mpoly_ring_type(typeof(AbstractAlgebra.ZZ))
AbstractAlgebra.Generic.MPolyRing{BigInt}
```
"""
mpoly_ring_type(x) = parent_type(mpoly_type(x))

function is_domain_type(::Type{T}) where {S <: RingElement, T <: MPolyRingElem{S}}
   return is_domain_type(S)
end

function is_exact_type(a::Type{T}) where {S <: RingElement, T <: MPolyRingElem{S}}
   return is_exact_type(S)
end

@doc raw"""
    number_of_generators(R::MPolyRing)

Return the number of variables in `R`.
"""
number_of_generators(R::MPolyRing) = number_of_variables(R)

@doc raw"""
    var_indices(p::MPolyRingElem{T}) where {T <: RingElement}

Return the indices of the variables actually occurring in $p$.
"""
function var_indices(p::MPolyRingElem{T}) where {T <: RingElement}
   isused = zeros(Int, nvars(parent(p)))
   for v in exponent_vectors(p)
      isused .|= v  # accumulate by OR-ing the exponent vectors
   end
   return findall(!iszero, isused)
end

@doc raw"""
    vars(p::MPolyRingElem{T}) where {T <: RingElement}

Return the variables actually occurring in $p$.
"""
function vars(p::MPolyRingElem{T}) where {T <: RingElement}
   R = parent(p)
   return [gen(R, i) for i in var_indices(p)]
end

@doc raw"""
    var_index(x::MPolyRingElem{T}) where {T <: RingElement}

Return the index of the given variable $x$. If $x$ is not a variable
in a multivariate polynomial ring, an exception is raised.
"""
function var_index(x::MPolyRingElem{T}) where {T <: RingElement}
  fl, i = _is_gen_with_index(x)
  if fl
    return i
  else
    error("Not a variable in var_index")
  end
end

# fallback method, MPolyRingElem subtypes can provide an optimized one
function _is_gen_with_index(x::MPolyRingElem)
  for i in 1:nvars(parent(x))
    is_gen(x, i) && return true, i
  end
  return false, 0
end

# fallback method for is_gen(x, i) -- most MPolyRingElem subtypes will provide
# a more efficient one, though for now this is needed for Nemo.FqMPolyRing
# (see < https://github.com/Nemocas/Nemo.jl/pull/2047>)
function is_gen(x::MPolyRingElem, i::Int)
  return is_monomial(x) == 1 && total_degree(x) == 1 && exponent(x, 1, i) == 1
end

characteristic(R::MPolyRing) = characteristic(base_ring(R))
is_known(::typeof(characteristic), R::MPolyRing) = is_known(characteristic, base_ring(R))

is_finite(R::MPolyRing) = is_trivial(base_ring(R)) || (nvars(R) == 0 && is_finite(base_ring(R)))
is_known(::typeof(is_finite), R::MPolyRing) =
  is_known(is_trivial, base_ring(R)) &&
    (is_trivial(base_ring(R)) || nvars(R) > 0 || is_known(is_finite, base_ring(R)))


###############################################################################
#
#   Multivariate coefficients
#
###############################################################################

@doc raw"""
    coeff(a::MPolyRingElem{T}, vars::Vector{Int}, exps::Vector{Int}) where T <: RingElement

Return the "coefficient" of $a$ (as a multivariate polynomial in the same
ring) of the monomial consisting of the product of the variables of the given
indices raised to the given exponents (note that not all variables need to
appear and the exponents can be zero). E.g. `coeff(f, [1, 3], [0, 2])` returns
the coefficient of $x^0*z^2$ in the polynomial $f$ (assuming variables
$x, y, z$ in that order).

# Examples

```jldoctest
julia> R, (x, y, z) = polynomial_ring(ZZ, [:x, :y, :z])
(Multivariate polynomial ring in 3 variables over integers, AbstractAlgebra.Generic.MPoly{BigInt}[x, y, z])

julia> f = x^4*y^2*z^2 - 2x^4*y*z^2 + 4x^4*z^2 + 2x^2*y^2 + x + 1
x^4*y^2*z^2 - 2*x^4*y*z^2 + 4*x^4*z^2 + 2*x^2*y^2 + x + 1

julia> coeff(f, [1, 3], [4, 2]) == coeff(f, [x, z], [4, 2])
true
```
"""
function coeff(a::MPolyRingElem{T}, vars::Vector{Int}, exps::Vector{Int}) where T <: RingElement
   @req allunique(vars) "Variables not unique"
   @req length(vars) == length(exps) "Number of variables does not match number of exponents"
   for i = 1:length(vars)
      @req 1 <= vars[i] <= nvars(parent(a)) "Variable index not in range"
      @req exps[i] >= 0 "Exponent must not be negative"
   end
   S = parent(a)
   M = Generic.MPolyBuildCtx(S)
   cvzip = zip(coefficients(a), exponent_vectors(a))
   for (c, v) in cvzip
      flag = true
      for j = 1:length(vars)
         if v[vars[j]] != exps[j]
            flag = false
            break
         else
            v[vars[j]] = 0
         end
      end
      if flag
         push_term!(M, c, v)
      end
   end
   return finish(M)
end

@doc raw"""
    coeff(a::T, vars::Vector{T}, exps::Vector{Int}) where T <: MPolyRingElem

Return the "coefficient" of $a$ (as a multivariate polynomial in the same
ring) of the monomial consisting of the product of the given variables
to the given exponents (note that not all variables need to appear and the
exponents can be zero). E.g. `coeff(f, [x, z], [0, 2])` returns the
coefficient of $x^0*z^2$ in the polynomial $f$.
"""
function coeff(a::T, vars::Vector{T}, exps::Vector{Int}) where T <: MPolyRingElem
   varidx = [var_index(x) for x in vars]
   return coeff(a, varidx, exps)
end

###############################################################################
#
#   Basic manipulation
#
###############################################################################

# Fallback hash function for multivariate polynomials implementing the
# iterators
function Base.hash(x::MPolyRingElem{T}, h::UInt) where {T <: RingElement}
   b = 0x53dd43cd511044d1%UInt
   for (e, c) in zip(exponent_vectors(x), coefficients(x))
      b = xor(b, hash(c, h), h)
      b = xor(b, hash(e, h), h)
      b = (b << 1) | (b >> (sizeof(Int)*8 - 1))
   end
   return b
end

@doc raw"""
    is_degree(s::Symbol)

Return `true` if the given symbol represents a degree ordering (deglex or
degrevlex).
"""
is_degree(s::Symbol) = s == :deglex || s == :degrevlex

@doc raw"""
    is_reverse(s::Symbol)

Return `true` if the given symbol represents a reverse ordering (degrevlex).
"""
is_reverse(s::Symbol) = s == :degrevlex

@doc raw"""
    coeff(f::MPolyRingElem{T}, m::MPolyRingElem{T}) where T <: RingElement

Return the coefficient of the monomial $m$ of the polynomial $f$. If there
is no such monomial, zero is returned.
"""
function coeff(f::MPolyRingElem{T}, m::MPolyRingElem{T}) where T <: RingElement
    !is_monomial(m) && error("Not a monomial in coeff")
    v1 = first(exponent_vectors(m))
    cvzip = zip(coefficients(f), exponent_vectors(f))
    for (c, v) in cvzip
        if v == v1
            return c
        end
    end
    return zero(base_ring(f))
end

@doc raw"""
    leading_coefficient(p::MPolyRingElem)

Return the leading coefficient of the polynomial $p$.

# Examples

```jldoctest
julia> R, (x, y) = polynomial_ring(ZZ, [:x, :y]; internal_ordering=:deglex);

julia> p = 2*x*y + 3*y^3 + 1
3*y^3 + 2*x*y + 1

julia> leading_coefficient(p)
3
```
"""
function leading_coefficient(p::MPolyRingElem{T}) where T <: RingElement
   @req !iszero(p) "Zero polynomial does not have a leading monomial"
   return first(coefficients(p))
end

@doc raw"""
    trailing_coefficient(p::MPolyRingElem)

Return the trailing coefficient of the polynomial $p$, i.e. the coefficient of
the last nonzero term.
"""
function trailing_coefficient(p::MPolyRingElem{T}) where T <: RingElement
   @req !iszero(p) "Zero polynomial does not have a leading monomial"
   coeff = zero(base_ring(p))
   for c in coefficients(p)
      coeff = c
   end
   return coeff
end

@doc raw"""
    tail(p::MPolyRingElem)

Return the tail of the polynomial $p$, i.e. the polynomial without its leading
term (if any).
"""
function tail(p::MPolyRingElem{T}) where T <: RingElement
   S = parent(p)
   if iszero(p)
      return S()
   end
   ctx = Generic.MPolyBuildCtx(S)
   tail_cv = Iterators.drop(zip(coefficients(p), exponent_vectors(p)), 1)
   for (c, v) in tail_cv
      push_term!(ctx, c, v)
   end
   return finish(ctx)
end

@doc raw"""
    constant_coefficient(p::MPolyRingElem)

Return the constant coefficient of the polynomial $p$ or zero if it doesn't
have one.
"""
function constant_coefficient(p::MPolyRingElem{T}) where T <: RingElement
   if !iszero(p)
      for (c, v) in zip(coefficients(p), exponent_vectors(p))
         if iszero(v)
            return c
         end
      end
   end
   return zero(base_ring(p))
end

@doc raw"""
    leading_monomial(p::MPolyRingElem)

Return the leading monomial of $p$.
This function throws an `ArgumentError` if $p$ is zero.
"""
function leading_monomial(p::MPolyRingElem{T}) where T <: RingElement
   @req !iszero(p) "Zero polynomial does not have a leading monomial"
   return first(monomials(p))
end

@doc raw"""
    leading_exponent_vector(p::MPolyRingElem)

Return the exponent vector of the leading term of $p$. The return is a Julia
1-dimensional array giving the exponent for each variable of the leading term.
This function throws an `ArgumentError` if $p$ is zero.
"""
function leading_exponent_vector(p::MPolyRingElem{T}) where T <: RingElement
   @req !iszero(p) "Zero polynomial does not have a leading exponent vector"
   return first(exponent_vectors(p))
end

@doc raw"""
    leading_term(p::MPolyRingElem)

Return the leading term of the polynomial p.
This function throws an `ArgumentError` if $p$ is zero.
"""
function leading_term(p::MPolyRingElem{T}) where T <: RingElement
   @req !iszero(p) "Zero polynomial does not have a leading term"
   return first(terms(p))
end

@doc raw"""
    degree(f::MPolyRingElem{T}, i::Int) where T <: RingElement

Return the degree of the polynomial $f$ in terms of the i-th variable.
"""
function degree(f::MPolyRingElem{T}, i::Int) where T <: RingElement
   biggest = -1
   if length(f) != 0
      R = parent(f)
      if internal_ordering(R) == :lex && i == 1
         biggest = first(exponent_vectors(f))[1]
      else
         for v in exponent_vectors(f)
            if v[i] > biggest
               biggest = v[i]
            end
         end
      end
   end
   return biggest
end

@doc raw"""
    degree(f::MPolyRingElem{T}, x::MPolyRingElem{T}) where T <: RingElement

Return the degree of the polynomial $f$ in terms of the variable $x$.
"""
function degree(f::MPolyRingElem{T}, x::MPolyRingElem{T}) where T <: RingElement
   return degree(f, var_index(x))
end

@doc raw"""
    degrees(f::MPolyRingElem{T}) where T <: RingElement

Return an array of the degrees of the polynomial $f$ in terms of each variable.
"""
function degrees(f::MPolyRingElem{T}) where T <: RingElement
   R = parent(f)
   if nvars(R) == 1 && internal_ordering(R) == :lex && length(f) > 0
      return first(exponent_vectors(f))
   else
      biggest = [-1 for i = 1:nvars(R)]
      for v in exponent_vectors(f)
         for j = 1:nvars(R)
            if v[j] > biggest[j]
               biggest[j] = v[j]
            end
         end
      end
      return biggest
   end
end

one(R::MPolyRing) = R(1)

zero(R::MPolyRing) = R(0)

function isone(x::MPolyRingElem{T}) where T <: RingElement
   return length(x) == 1 && iszero(first(exponent_vectors(x))) &&
          first(coefficients(x)) == 1
end

iszero(x::MPolyRingElem{T}) where T <: RingElement = length(x) == 0

function is_unit(f::T) where {T <: MPolyRingElem}
  # A polynomial over a commutative ring is a unit iff its
  # constant term is a unit and all other coefficients are nilpotent:
  # see e.g. <https://kconrad.math.uconn.edu/blurbs/ringtheory/polynomial-properties.pdf> for a proof.
  # For constant polynomials we delegate to the coefficient ring:
  is_constant(f) && return is_unit(constant_coefficient(f))
  # Here deg(f) > 0.
  # Over an integral domain, non-constant polynomials are never units:
  is_domain_type(base_ring_type(T)) && return false
  constant_term_is_unit = false
  for (c, expv) in zip(coefficients(f), exponent_vectors(f))
    if is_zero(expv)
      is_unit(c) || return false
      constant_term_is_unit = true
    else
      is_nilpotent(c) || return false
    end
  end
  return constant_term_is_unit  # handles the case that there is no constant term
end

function content(a::MPolyRingElem{T}) where T <: RingElement
   z = zero(coefficient_ring(a))
   for c in coefficients(a)
      z = gcd!(z, c)
   end
   return z
end


function is_nilpotent(f::T) where {T <: MPolyRingElem}
  # Over a commutative ring a poly is nilpotent iff all coeffs are nilpotent.
  is_domain_type(T) && return is_zero(f)
  return all(is_nilpotent, coefficients(f))
end


function is_zero_divisor(x::MPolyRingElem{T}) where T <: RingElement
  is_domain_type(T) && return is_zero(x)
  return is_zero_divisor(content(x))
end

function is_zero_divisor_with_annihilator(a::MPolyRingElem{T}) where T <: RingElement
   f, b = is_zero_divisor_with_annihilator(content(a))
   return f, parent(a)(b)
end

@doc raw"""
    is_constant(x::MPolyRingElem{T}) where T <: RingElement

Return `true` if `x` is a degree zero polynomial or the zero polynomial, i.e.
a constant polynomial.
"""
function is_constant(x::MPolyRingElem{T}) where T <: RingElement
    return length(x) == 0 || (length(x) == 1 &&
                        iszero(first(exponent_vectors(x))))
end

@doc raw"""
    is_term(x::MPolyRingElem)

Return `true` if the given polynomial has precisely one term.
"""
is_term(x::MPolyRingElem{T}) where T <: RingElement = length(x) == 1

@doc raw"""
    is_monomial(x::MPolyRingElem)

Return `true` if the given polynomial has precisely one term whose coefficient is one.
"""
function is_monomial(x::MPolyRingElem{T}) where T <: RingElement
   return length(x) == 1 && isone(first(coefficients(x)))
end

function exponent_vector!(e::Vector{S}, a::MPolyRingElem{T}, i::Int) where {T <: RingElement, S}
   return [S(x) for x in exponent_vector(a, i)]
end

function exponent_vector(::Type{Vector{S}}, a::MPolyRingElem{T}, i::Int) where {T <: RingElement, S}
   return [S(x) for x in exponent_vector(a, i)]
end

function coeff!(c::T, a::MPolyRingElem{T}, i::Int) where {T <: RingElement}
   return coeff(a, i)
end

function term!(t::T, a::T, i::Int) where {T <: MPolyRingElem}
   return term(a, i)
end

function monomial!(m::T, a::T, i::Int) where {T <: MPolyRingElem}
   return monomial(a, i)
end

@doc raw"""
    term(R::MPolyRing, c::RingElement, exps::Vector{Int})

Return the term in `R` corresponding to the given exponent vector with coefficient `c`.
"""
function term(R::MPolyRing, c::RingElement, exps::Vector{Int})
   @req length(exps) == nvars(R) "length of exponent vector should match the number of variables"
   return setcoeff!(zero(R), exps, coefficient_ring(R)(c))
end

@doc raw"""
    monomial(R::MPolyRing, exps::Vector{Int})

Return the monomial in `R` corresponding to the given exponent vector.
"""
monomial(R::MPolyRing, exps::Vector{Int}) = term(R, one(coefficient_ring(R)), exps)

###############################################################################
#
#   Iterators
#
###############################################################################

@doc raw"""
    coefficients(a::MPolyRingElem{T}; inplace::Bool = false) where T <: RingElement

Return an iterator for the coefficients of the given polynomial. To retrieve
an array of the coefficients, use `collect(coefficients(a))`.

If `inplace` is `true`, the elements of the iterator may share their memory. This
means that an element returned by the iterator may be overwritten 'in place' in
the next iteration step. This may result in significantly fewer memory allocations.
However, using the in-place version is only meaningful, if just one element of
the iterator is needed at any time. For example, calling `collect` on this
iterator will not give useful results.
"""
function coefficients(a::MPolyRingElem{T}; inplace::Bool = false) where T <: RingElement
   return Generic.MPolyCoeffs(a, inplace=inplace)
end

@doc raw"""
    exponent_vectors(a::MPolyRingElem{T}; inplace::Bool = false) where T <: RingElement

Return an iterator for the exponent vectors of the given polynomial. To
retrieve an array of the exponent vectors, use
`collect(exponent_vectors(a))`.

If `inplace` is `true`, the elements of the iterator may share their memory. This
means that an element returned by the iterator may be overwritten 'in place' in
the next iteration step. This may result in significantly fewer memory allocations.
However, using the in-place version is only meaningful, if just one element of
the iterator is needed at any time. For example, calling `collect` on this
iterator will not give useful results.
"""
function exponent_vectors(a::MPolyRingElem{T}; inplace::Bool = false) where T <: RingElement
   return Generic.MPolyExponentVectors(a, inplace=inplace)
end

function exponent_vectors(::Type{Vector{S}}, a::MPolyRingElem{T}; inplace::Bool = false) where {T <: RingElement, S}
   return Generic.MPolyExponentVectors(Vector{S}, a, inplace=inplace)
end

@doc raw"""
    monomials(a::MPolyRingElem{T}; inplace::Bool = false) where T <: RingElement

Return an iterator for the monomials of the given polynomial. To retrieve
an array of the monomials, use `collect(monomials(a))`.

If `inplace` is `true`, the elements of the iterator may share their memory. This
means that an element returned by the iterator may be overwritten 'in place' in
the next iteration step. This may result in significantly fewer memory allocations.
However, using the in-place version is only meaningful, if just one element of
the iterator is needed at any time. For example, calling `collect` on this
iterator will not give useful results.
"""
function monomials(a::MPolyRingElem{T}; inplace::Bool = false) where T <: RingElement
   return Generic.MPolyMonomials(a, inplace=inplace)
end

@doc raw"""
    terms(a::MPolyRingElem{T}; inplace::Bool = false) where T <: RingElement

Return an iterator for the terms of the given polynomial. To retrieve
an array of the terms, use `collect(terms(a))`.

If `inplace` is `true`, the elements of the iterator may share their memory. This
means that an element returned by the iterator may be overwritten 'in place' in
the next iteration step. This may result in significantly fewer memory allocations.
However, using the in-place version is only meaningful, if just one element of
the iterator is needed at any time. For example, calling `collect` on this
iterator will not give useful results.
"""
function terms(a::MPolyRingElem{T}; inplace::Bool = false) where T <: RingElement
   return Generic.MPolyTerms(a, inplace=inplace)
end

###############################################################################
#
#   String I/O
#
###############################################################################

function expressify(a::MPolyRingElem, x = symbols(parent(a)); context = nothing)
   sum = Expr(:call, :+)
   n = nvars(parent(a))
   for (c, v) in zip(coefficients(a), exponent_vectors(a))
      prod = Expr(:call, :*)
      if !isone(c)
         push!(prod.args, expressify(c, context = context))
      end
      for i in 1:n
         if v[i] > 1
            push!(prod.args, Expr(:call, :^, x[i], v[i]))
         elseif v[i] == 1
            push!(prod.args, x[i])
         end
      end
      push!(sum.args, prod)
   end
   return sum
end

@enable_all_show_via_expressify MPolyRingElem

function show(io::IO, mime::MIME"text/plain", p::MPolyRing)
  @show_name(io, p)
  @show_special(io, mime, p)

  print(io, "Multivariate polynomial ring")
  print(io, " in ", ItemQuantity(nvars(p), "variable"), " ")
  print_abbreviated_list(io, symbols(p))
  println(io)
  io = pretty(io)
  print(io, Indent(), "over ", Lowercase(), base_ring(p))
  print(io, Dedent())
end

function show(io::IO, p::MPolyRing)
  @show_name(io, p)
  @show_special(io, p)
  if is_terse(io)
    print(io, "Multivariate polynomial ring")
  else
    io = pretty(io)
    print(io, "Multivariate polynomial ring in ", ItemQuantity(nvars(p), "variable"))
    print(terse(io), " over ", Lowercase(), base_ring(p))
  end
end

function canonical_unit(x::MPolyRingElem)
   if length(x) == 0
      return base_ring(x)()
   else
      return canonical_unit(coeff(x, 1))
   end
end

###############################################################################
#
#   Inflation/deflation
#
###############################################################################

@doc raw"""
    deflation(f::MPolyRingElem{T}) where T <: RingElement

Compute deflation parameters for the exponents of the polynomial $f$. This
is a pair of arrays of integers, the first array of which (the shift) gives
the minimum exponent for each variable of the polynomial, and the second of
which (the deflation) gives the gcds of all the exponents after subtracting
the shift, again per variable. This functionality is used by gcd (and can be
used by factorisation algorithms).

# Examples

```jldoctest
julia> R, (x, y) = polynomial_ring(ZZ, [:x, :y])
(Multivariate polynomial ring in 2 variables over integers, AbstractAlgebra.Generic.MPoly{BigInt}[x, y])

julia> f = x^7*y^8 + 3*x^4*y^8 - x^4*y^2 + 5x*y^5 - x*y^2
x^7*y^8 + 3*x^4*y^8 - x^4*y^2 + 5*x*y^5 - x*y^2

julia> shift, defl = deflation(f)
([1, 2], [3, 3])
```
"""
function deflation(f::MPolyRingElem{T}) where T <: RingElement
   N = nvars(parent(f))
   if length(f) == 0
      return [0 for i in 1:N], [0 for i in 1:N]
   end
   defl = [0 for i in 1:N]
   shift = first(exponent_vectors(f))
   for v in Iterators.drop(exponent_vectors(f), 1)
      for j = 1:N
         exj = v[j]
         if exj < shift[j]
            defl[j] = defl[j] == 1 ? 1 : gcd(defl[j], shift[j] - exj)
            shift[j] = exj
         else
            defl[j] = defl[j] == 1 ? 1 : gcd(defl[j], exj - shift[j])
         end
      end
   end
   return shift, defl
end

@doc raw"""
    deflate(f::MPolyRingElem{T}, shift::Vector{Int}, defl::Vector{Int}) where T <: RingElement

Return a polynomial with the same coefficients as $f$ but whose exponents
have been reduced by the given shifts (supplied as an array of shifts,
one for each variable), then deflated (divided) by the given exponents
(again supplied as an array of deflation factors, one for each variable).
The algorithm automatically replaces a deflation of $0$ by $1$, to avoid
division by $0$.

# Examples

```jldoctest
julia> R, (x, y) = polynomial_ring(ZZ, [:x, :y])
(Multivariate polynomial ring in 2 variables over integers, AbstractAlgebra.Generic.MPoly{BigInt}[x, y])

julia> deflate(x^7*y^8 + 3*x^4*y^8 - x^4*y^2 + 5x*y^5 - x*y^2, [1, 2], [3, 3])
x^2*y^2 + 3*x*y^2 - x + 5*y - 1
```
"""
function deflate(f::MPolyRingElem{T}, shift::Vector{Int}, defl::Vector{Int}) where T <: RingElement
   S = parent(f)
   N = nvars(S)
   for i = 1:N
      if defl[i] == 0
         defl[i] = 1
      end
   end
   M = Generic.MPolyBuildCtx(S)
   cvzip = zip(coefficients(f), exponent_vectors(f))
   for (c, v) in cvzip
      for j = 1:N
         v[j] = div(v[j] - shift[j], defl[j])
      end
      push_term!(M, c, v)
   end
   return finish(M)
end

@doc raw"""
    deflate(f::MPolyRingElem{T}, defl::Vector{Int}) where T <: RingElement

Return a polynomial with the same coefficients as $f$ but whose exponents have
been deflated (divided) by the given exponents (supplied as an array of
deflation factors, one for each variable).

The algorithm automatically replaces a deflation of $0$ by $1$, to avoid
division by $0$.
"""
function deflate(f::MPolyRingElem{T}, defl::Vector{Int}) where T <: RingElement
   return deflate(f, [0 for i in 1:nvars(parent(f))], defl)
end

@doc raw"""
    deflate(f::MPolyRingElem{T}, defl::Vector{Int}) where T <: RingElement

Return a polynomial with the same coefficients as $f$ but whose exponents have
been deflated maximally, i.e. with each exponent divide by the largest integer
which divides the degrees of all exponents of that variable in $f$.
"""
function deflate(f::MPolyRingElem{T}) where T <: RingElement
   shift, defl = deflation(f)
   defl = gcd.(shift, defl)
   return deflate(f, defl), defl
end

function inflate_deflate_vectors(R::MPolyRing, vars::Vector{Int}, shift::Vector{Int}, defl::Vector{Int})::Tuple{Vector{Int},Vector{Int}}
   @req allunique(vars) "Variables not unique"
   !(length(vars) == length(shift) == length(defl)) && error("Number of variables does not match lengths of shift and deflation vectors")
   shift1 = zeros(Int, nvars(R))
   defl1 = ones(Int, nvars(R))
   for i in 1:(length(vars))
      @req 1 <= vars[i] <= nvars(R) "Variable index not in range"
      shift1[vars[i]] = shift[i]
      defl1[vars[i]] = defl[i]
   end
   return (shift1, defl1)
end

@doc raw"""
    deflate(f::MPolyRingElem, vars::Vector{Int}, shift::Vector{Int}, defl::Vector{Int})

Return a polynomial with the same coefficients as $f$ but where exponents of
some variables (supplied as an array of variable indices) have been reduced by
the given shifts (supplied as an array of shifts), then deflated (divided) by
the given exponents (again supplied as an array of deflation factors). The
algorithm automatically replaces a deflation of $0$ by $1$, to avoid division by
$0$.
"""
function deflate(f::MPolyRingElem, vars::Vector{Int}, shift::Vector{Int}, defl::Vector{Int})
   (shift1, defl1) = inflate_deflate_vectors(parent(f), vars, shift, defl)
   return deflate(f, shift1, defl1)
end

@doc raw"""
    deflate(f::T, vars::Vector{T}, shift::Vector{Int}, defl::Vector{Int}) where T <: MPolyRingElem

Return a polynomial with the same coefficients as $f$ but where the exponents of
the given variables have been reduced by the given shifts (supplied as an array
of shifts), then deflated (divided) by the given exponents (again supplied as an
array of deflation factors). The algorithm automatically replaces a deflation of
$0$ by $1$, to avoid division by $0$.

# Examples

```jldoctest
julia> R, (x, y) = polynomial_ring(ZZ, [:x, :y])
(Multivariate polynomial ring in 2 variables over integers, AbstractAlgebra.Generic.MPoly{BigInt}[x, y])

julia> g = (x + y + 1)^2
x^2 + 2*x*y + 2*x + y^2 + 2*y + 1

julia> g0 = coeff(g, [y], [0])
x^2 + 2*x + 1

julia> deflate(g - g0, [y], [1], [1])
2*x + y + 2
```
"""
function deflate(f::T, vars::Vector{T}, shift::Vector{Int}, defl::Vector{Int}) where T <: MPolyRingElem
   varidx = [var_index(x) for x in vars]
   return deflate(f, varidx, shift, defl)
end


@doc raw"""
    inflate(f::MPolyRingElem{T}, shift::Vector{Int}, defl::Vector{Int}) where T <: RingElement

Return a polynomial with the same coefficients as $f$ but whose exponents
have been inflated (multiplied) by the given deflation exponents (supplied
as an array of inflation factors, one for each variable) and then increased
by the given shifts (again supplied as an array of shifts, one for each
variable).

# Examples

```jldoctest
julia> R, (x, y) = polynomial_ring(ZZ, [:x, :y])
(Multivariate polynomial ring in 2 variables over integers, AbstractAlgebra.Generic.MPoly{BigInt}[x, y])

julia> inflate(x^2*y^2 + 3*x*y^2 - x + 5*y - 1, [1, 2], [3, 3])
x^7*y^8 + 3*x^4*y^8 - x^4*y^2 + 5*x*y^5 - x*y^2
```
"""
function inflate(f::MPolyRingElem{T}, shift::Vector{Int}, defl::Vector{Int}) where T <: RingElement
   S = parent(f)
   N = nvars(S)
   M = Generic.MPolyBuildCtx(S)
   cvzip = zip(coefficients(f), exponent_vectors(f))
   for (c, v) in cvzip
      for j = 1:N
         v[j] = v[j]*defl[j] + shift[j]
      end
      push_term!(M, c, v)
   end
   return finish(M)
end

@doc raw"""
    inflate(f::MPolyRingElem{T}, defl::Vector{Int}) where T <: RingElement

Return a polynomial with the same coefficients as $f$ but whose exponents
have been inflated (multiplied) by the given deflation exponents (supplied
as an array of inflation factors, one for each variable).
"""
function inflate(f::MPolyRingElem{T}, defl::Vector{Int}) where T <: RingElement
   return inflate(f, [0 for i in 1:nvars(parent(f))], defl)
end

@doc raw"""
    inflate(f::MPolyRingElem, vars::Vector{Int}, shift::Vector{Int}, defl::Vector{Int})

Return a polynomial with the same coefficients as $f$ but where exponents of
some variables (supplied as an array of variable indices) have been inflated
(multiplied) by the given deflation exponents (supplied as an array of inflation
factors) and then increased by the given shifts (again supplied as an array of
shifts).
"""
function inflate(f::MPolyRingElem, vars::Vector{Int}, shift::Vector{Int}, defl::Vector{Int})
   (shift1, defl1) = inflate_deflate_vectors(parent(f), vars, shift, defl)
   return inflate(f, shift1, defl1)
end

@doc raw"""
    inflate(f::T, vars::Vector{T}, shift::Vector{Int}, defl::Vector{Int}) where T <: MPolyRingElem

Return a polynomial with the same coefficients as $f$ but where the exponents of
the given variables have been inflated (multiplied) by the given deflation
exponents (supplied as an array of inflation factors) and then increased by the
given shifts (again supplied as an array of shifts).
"""
function inflate(f::T, vars::Vector{T}, shift::Vector{Int}, defl::Vector{Int}) where T <: MPolyRingElem
   varidx = [var_index(x) for x in vars]
   return inflate(f, varidx, shift, defl)
end


################################################################################
#
#   Remove and valuation
#
################################################################################

@doc raw"""
    remove(z::MPolyRingElem{T}, p::MPolyRingElem{T}) where {T <: RingElement}

Compute the valuation of $z$ at $p$, that is, the largest $k$ such that
$p^k$ divides $z$. Additionally, $z/p^k$ is returned as the second return.
value.

See also `valuation`, which only returns the valuation.
"""
function remove(z::MPolyRingElem{T}, p::MPolyRingElem{T}) where {T <: RingElement}
   check_parent(z, p)
   @req !iszero(z) "Element must be non-zero"
   @req !is_unit(p) "Element must be a non-unit"
   fl, q = divides(z, p)
   if !fl
      return 0, z
   end
   v = 0
   qn = q
   while fl
      q = qn
      fl, qn = divides(q, p)
      v += 1
   end
   return v, q
end

@doc raw"""
    valuation(z::MPolyRingElem{T}, p::MPolyRingElem{T}) where {T <: RingElement}

Compute the valuation of $z$ at $p$, that is, the largest $k$ such that
$p^k$ divides $z$.

See also `remove`, which also returns $z/p^k$.
"""
function valuation(z::MPolyRingElem{T}, p::MPolyRingElem{T}) where {T <: RingElement}
  v, _ = remove(z, p)
  return v
end

###############################################################################
#
#   Evaluation
#
###############################################################################

@doc raw"""
    evaluate(a::MPolyRingElem{T}, vals::Vector{U}) where {T <: RingElement, U}

Evaluate the polynomial expression by substituting in the array of values for
each of the variables. The evaluation will succeed if multiplication is
defined between elements of the coefficient ring of $a$ and elements of the
supplied vector.

# Examples

```jldoctest
julia> R, (x, y) = polynomial_ring(ZZ, [:x, :y])
(Multivariate polynomial ring in 2 variables over integers, AbstractAlgebra.Generic.MPoly{BigInt}[x, y])

julia> f = 2x^2*y^2 + 3x + y + 1
2*x^2*y^2 + 3*x + y + 1

julia> evaluate(f, BigInt[1, 2])
14

julia> evaluate(f, [QQ(1), QQ(2)])
14//1

julia> evaluate(f, [1, 2])
14

julia> f(1, 2) == 14
true

julia> evaluate(f, [x + y, 2y - x])
2*x^4 - 4*x^3*y - 6*x^2*y^2 + 8*x*y^3 + 2*x + 8*y^4 + 5*y + 1

julia> f(x + y, 2y - x)
2*x^4 - 4*x^3*y - 6*x^2*y^2 + 8*x*y^3 + 2*x + 8*y^4 + 5*y + 1

julia> R, (x, y, z) = polynomial_ring(ZZ, [:x, :y, :z])
(Multivariate polynomial ring in 3 variables over integers, AbstractAlgebra.Generic.MPoly{BigInt}[x, y, z])

julia> f = x^2*y^2 + 2x*z + 3y*z + z + 1
x^2*y^2 + 2*x*z + 3*y*z + z + 1

julia> evaluate(f, [1, 3], [3, 4])
9*y^2 + 12*y + 29

julia> evaluate(f, [x, z], [3, 4])
9*y^2 + 12*y + 29

julia> evaluate(f, [1, 2], [x + z, x - z])
x^4 - 2*x^2*z^2 + 5*x*z + z^4 - z^2 + z + 1

julia> S = matrix_ring(ZZ, 2)
Matrix ring of degree 2
  over integers

julia> M1 = S([1 2; 3 4])
[1   2]
[3   4]

julia> M2 = S([2 3; 1 -1])
[2    3]
[1   -1]

julia> M3 = S([-1 1; 1 1])
[-1   1]
[ 1   1]

julia> evaluate(f, [M1, M2, M3])
[ 64    83]
[124   149]
```
"""
function evaluate(a::MPolyRingElem{T}, vals::Vector{U}) where {T <: RingElement, U}
   @req length(vals) == nvars(parent(a)) "Number of variables does not match number of values"
   R = base_ring(a)
   if (U <: Integer && U !== BigInt) ||
      (U <: Rational && U !== Rational{BigInt})
      c = zero(R)*zero(U)
      V = typeof(c)
      if U !== V
         return evaluate(a, [parent(c)(v) for v in vals])
      end
   end
   @req !isempty(vals) "No values supplied"
   powers = [Dict{Int, U}() for i in 1:length(vals)]
   # The best we can do here is to cache previously used powers of the values
   # being substituted, as we cannot assume anything about the relative
   # performance of powering vs multiplication. The function should not try
   # to optimise computing new powers in any way.
   # Note that this function accepts values in a non-commutative ring, so operations
   # must be done in a certain order.
   # But addition is associative.
   S = parent(one(R)*one(parent(vals[1])))
   r = zero(S)
   cvzip = zip(coefficients(a), exponent_vectors(a))
   for (c, v) in cvzip
      t = one(S)
      for j = 1:length(vals)
         exp = v[j]
         pe = get!(powers[j], exp) do
            if iszero(exp)
               return one(vals[j])
            end
            return vals[j]^exp
         end
         t = mul!(t, pe)
      end
      r = add!(r, c*t)
   end
   return r
end

@doc raw"""
    evaluate(a::MPolyRingElem{T}, vars::Vector{Int}, vals::Vector{U}) where {T <: RingElement, U <: RingElement}

Evaluate the polynomial expression by substituting in the supplied values in
the array `vals` for the corresponding variables with indices given by the
array `vars`. The evaluation will succeed if multiplication is defined between
elements of the coefficient ring of $a$ and elements of `vals`.
"""
function evaluate(a::MPolyRingElem{T}, vars::Vector{Int}, vals::Vector{U}) where {T <: RingElement, U <: RingElement}
   @req allunique(vars) "Variables not unique"
   @req length(vars) == length(vals) "Number of variables does not match number of values"
   for i = 1:length(vars)
      @req 1 <= vars[i] <= nvars(parent(a)) "Variable index not in range"
   end

   if length(vars) == 0
     return a
   end

   S = parent(a)
   R = base_ring(a)
   return _evaluate(a, S, R, vars, vals)
end

function _evaluate(a, S, R, vars, vals::Vector{U}) where {U <: Integer}
  c = zero(R) * zero(U)
  V = typeof(c)
  if V === U
     powers = Dict{Int, U}[Dict{Int, U}() for i in 1:length(vals)]
     return __evaluate(a, vars, vals, powers)
  else
     vals2 = V[parent(c)(v) for v in vals]
     powers = Dict{Int, V}[Dict{Int, V}() for i in 1:length(vals)]
     return __evaluate(a, vars, vals2, powers)
  end
end

function _evaluate(a, S, R, vars, vals::Vector{U}) where {U <: Rational}
  c = zero(R) * zero(U)
  V = typeof(c)
  if V === U
     powers = Dict{Int, U}[Dict{Int, U}() for i in 1:length(vals)]
     return __evaluate(a, vars, vals, powers)
  else
     vals2 = V[parent(c)(v) for v in vals]
     powers = Dict{Int, V}[Dict{Int, V}() for i in 1:length(vals)]
     return __evaluate(a, vars, vals2, powers)
  end
end

function _evaluate(a, S, R, vars, vals::Vector{U}) where {U <: RingElement}
  powers = Dict{Int, U}[Dict{Int, U}() for i in 1:length(vals)]
  return __evaluate(a, vars, vals, powers)
end

function _evaluate(a, S, R, vars, vals::Vector{BigInt})
  powers = Dict{Int, BigInt}[Dict{Int, BigInt}() for i in 1:length(vals)]
  return __evaluate(a, vars, vals, powers)
end

function _evaluate(a, S, R, vars, vals::Vector{Rational{BigInt}})
  powers = Dict{Int, Rational{BigInt}}[Dict{Int, Rational{BigInt}}() for i in 1:length(vals)]
  return __evaluate(a, vars, vals, powers)
end

function __evaluate(a, vars, vals, powers)
   R = base_ring(a)
   S = parent(a)
   # The best we can do here is to cache previously used powers of the values
   # being substituted, as we cannot assume anything about the relative
   # performance of powering vs multiplication. The function should not try
   # to optimise computing new powers in any way.

   # We use a geobucket if the result will be an element in the same ring as a
   if parent(vals[1] * one(S)) == S
     r = Generic.geobucket(S)
     cvzip = zip(coefficients(a), exponent_vectors(a))
     for (c, v) in cvzip
        t = one(S)
        for j = 1:length(vars)
           varnum = vars[j]
           exp = v[varnum]
           if iszero(exp)
             v[varnum] = 0
             continue
           end
           pe = get!(powers[j], exp) do
              return vals[j]^exp
           end
           t = mul!(t, pe)
           v[varnum] = 0
        end
        M = Generic.MPolyBuildCtx(S)
        push_term!(M, c, v)
        push!(r, t*finish(M))
     end
     return finish(r)
   else
     K = parent(one(S) * vals[1])
     r = zero(K)
     cvzip = zip(coefficients(a), exponent_vectors(a))
     for (c, v) in cvzip
        t = one(K)
        for j = 1:length(vars)
           varnum = vars[j]
           exp = v[varnum]
           if iszero(exp)
             v[varnum] = 0
             continue
           end
           pe = get!(powers[j], exp) do
              return vals[j]^exp
           end
           t = mul!(t, pe)
           v[varnum] = 0
        end
        M = Generic.MPolyBuildCtx(S)
        push_term!(M, c, v)
        r = add!(r, t*finish(M))
     end
     return r
   end
end

@doc raw"""
    evaluate(a::S, vars::Vector{S}, vals::Vector{U}) where {S <: MPolyRingElem{T}, U <: RingElement} where T <: RingElement

Evaluate the polynomial expression by substituting in the supplied values in
the array `vals` for the corresponding variables (supplied as polynomials)
given by the array `vars`. The evaluation will succeed if multiplication is
defined between elements of the coefficient ring of $a$ and elements of `vals`.
"""
function evaluate(a::S, vars::Vector{S}, vals::Vector{U}) where {S <: MPolyRingElem{T}, U <: RingElement} where T <: RingElement
   varidx = Int[var_index(x) for x in vars]
   return evaluate(a, varidx, vals)
end

@doc raw"""
    evaluate(a::MPolyRingElem, val_pairs::Pair{Symbol, <:RingElement}...)

Evaluate the polynomial `a` at the supplied variable-value pairs; the values must be in a commutative ring. The result will be an element of the parent of `a`. The values
can alternatively be supplied as a dictionary or through keyword arguments as shown in the example below.

```jldoctest
julia> R, (x, y) = polynomial_ring(ZZ, [:x,:y]);

julia> f = x + y;

julia> evaluate(f, :x => 2)
y + 2

julia> evaluate(f, :x => 2, :y => 3)
5

julia> evaluate(f, Dict(:x => 2, :y => 3))
5

julia> f(x=2,y=3)
5
```
"""
function evaluate(a::MPolyRingElem, val_pairs::Pair{Symbol, <:RingElement}...)
   isempty(val_pairs) && return a
   ss = symbols(parent(a))
   vars = Array{Int}(undef, length(val_pairs))
   vals = Array{RingElement}(undef, length(val_pairs))
   for (i, (var, val)) in enumerate(val_pairs)
     vari = findfirst(isequal(var), ss)
     vari === nothing && error("Polynomial ring has no variable $var")
     findnext(isequal(var), ss, vari+1) === nothing || error("$var is ambiguous")
     vars[i] = vari
     vals[i] = val
   end
   return evaluate(a, vars, vals)
end

evaluate(a::MPolyRingElem, val_dict::Dict{Symbol, <:RingElement}) = evaluate(a, val_dict...)

(a::MPolyRingElem)(;kwargs...) = evaluate(a, kwargs...)

@doc raw"""
    (a::MPolyRingElem)(val::NCRingElement, vals::NCRingElement...)

Evaluate the polynomial `a` at the supplied values; the $k$-th supplied value
specifies the image of the $k$-th variable in the polynomial ring of `a`.  The
supplied values may be in commutative or non-commutative rings -- the
supplied values should anyway commute amongst themselves. The
evaluation will succeed if each product from a term in `a`  is defined.
"""
(a::MPolyRingElem)(val::NCRingElement, vals::NCRingElement...) = evaluate(a, [val, vals...])

################################################################################
#
#  Derivative
#
################################################################################

@doc raw"""
    derivative(f::MPolyRingElem{T}, j::Int) where {T <: RingElement}

Return the partial derivative of `f` with respect to $j$-th variable
of the polynomial ring.
"""
function derivative(f::MPolyRingElem{T}, j::Int) where T <: RingElement
   R = parent(f)
   iterz = zip(coefficients(f), exponent_vectors(f))
   Ctx = Generic.MPolyBuildCtx(R)
   for (c, v) in iterz
      if v[j] >= 1
         prod = c*v[j]
         v[j] -= 1
         push_term!(Ctx, prod, v)
      end
   end
   return finish(Ctx)
end

@doc raw"""
    derivative(f::MPolyRingElem{T}, x::MPolyRingElem{T}) where T <: RingElement

Return the partial derivative of `f` with respect to `x`. The value `x` must
be a generator of the polynomial ring of `f`.

# Examples

```jldoctest
julia> R, (x, y) = AbstractAlgebra.polynomial_ring(ZZ, [:x, :y])
(Multivariate polynomial ring in 2 variables over integers, AbstractAlgebra.Generic.MPoly{BigInt}[x, y])

julia> f = x*y + x + y + 1
x*y + x + y + 1

julia> derivative(f, x)
y + 1

julia> derivative(f, y)
x + 1

julia> derivative(f, 1)
y + 1

julia> derivative(f, 2)
x + 1
```
"""
function derivative(f::MPolyRingElem{T}, x::MPolyRingElem{T}) where T <: RingElement
   return derivative(f, var_index(x))
end

###############################################################################
#
#   Pseudo division
#
###############################################################################

@doc raw"""
    pseudorem(p::MPolyRingElem{T}, q::MPolyRingElem{T}, i::Int) where {T <: RingElement} -> MPolyRingElem{T}
    pseudorem(p::MPolyRingElem{T}, q::MPolyRingElem{T}, v::MPolyRingElem{T}) where {T <: RingElement} -> MPolyRingElem{T}

Return the pseudoremainder $r$ of $p$ divided by $q$ in the $i$-th variable (or the
variable $v$), i.e. $\operatorname{lc}(q)^k p = s q + r$ with $\deg(r) < \deg(q)$ for some $s$, where
$k = \max(\deg(p) - \deg(q) + 1, 0)$ and $\operatorname{lc}$ and $\deg$ refer to that variable.
The variable can be given either by its index $i$ or as the generator $v$ of the parent ring.
Pseudodivision requires the coefficients to lie in an exact ring. If $q = 0$, a `DivideError()` is
thrown.

# Examples

```jldoctest
julia> R, (x, y) = polynomial_ring(ZZ, [:x, :y])
(Multivariate polynomial ring in 2 variables over integers, AbstractAlgebra.Generic.MPoly{BigInt}[x, y])

julia> p = x*y^2 + (x + 1)*y + 3
x*y^2 + x*y + y + 3

julia> q = (x + 1)*y + (x^3 + 2x + 2)
x^3 + x*y + 2*x + y + 2

julia> pseudorem(p, q, 1)
x*y^2 + x*y + y + 3

julia> pseudorem(p, q, y)
x^7 + 3*x^5 + 2*x^4 + x^3 + 5*x^2 + 4*x + 1
```
"""
function pseudorem(p::MPolyRingElem{T}, q::MPolyRingElem{T}, i::Int) where {T <: RingElement}
  return __pseudodivrem(p, q, i, false)[2]
end

function pseudorem(p::MPolyRingElem{T}, q::MPolyRingElem{T}, v::MPolyRingElem{T}) where {T <: RingElement}
  check_parent(p, v)
  return pseudorem(p, q, var_index(v))
end

@doc raw"""
    pseudodivrem(p::MPolyRingElem{T}, q::MPolyRingElem{T}, i::Int) where {T <: RingElement} -> Tuple{MPolyRingElem{T}, MPolyRingElem{T}}
    pseudodivrem(p::MPolyRingElem{T}, q::MPolyRingElem{T}, v::MPolyRingElem{T}) where {T <: RingElement} -> Tuple{MPolyRingElem{T}, MPolyRingElem{T}}

Return a tuple `(s, r)` consisting of the pseudoquotient $s$ and pseudoremainder $r$ of $p$
divided by $q$ in the $i$-th variable (or the variable $v$), i.e.
$\operatorname{lc}(q)^k p = s q + r$ with $\deg(r) < \deg(q)$, where $k = \max(\deg(p) - \deg(q) + 1, 0)$
and $\operatorname{lc}$ and $\deg$ refer to that variable.
The variable can be given either by its index $i$ or as the generator $v$ of the parent ring.
Pseudodivision requires the coefficients to lie in an exact ring. If $q = 0$, a `DivideError()` is
thrown.

# Examples

```jldoctest
julia> R, (x, y) = polynomial_ring(ZZ, [:x, :y])
(Multivariate polynomial ring in 2 variables over integers, AbstractAlgebra.Generic.MPoly{BigInt}[x, y])

julia> p = x*y^2 + (x + 1)*y + 3
x*y^2 + x*y + y + 3

julia> q = (x + 1)*y + (x^3 + 2x + 2)
x^3 + x*y + 2*x + y + 2

julia> pseudodivrem(p, q, 1)
(0, x*y^2 + x*y + y + 3)

julia> pseudodivrem(p, q, y)
(-x^4 + x^2*y - x^2 + x*y + 1, x^7 + 3*x^5 + 2*x^4 + x^3 + 5*x^2 + 4*x + 1)
```
"""
function pseudodivrem(p::MPolyRingElem{T}, q::MPolyRingElem{T}, i::Int) where {T <: RingElement}
  return __pseudodivrem(p, q, i, true)
end

function pseudodivrem(p::MPolyRingElem{T}, q::MPolyRingElem{T}, v::MPolyRingElem{T}) where {T <: RingElement}
  check_parent(p, v)
  return pseudodivrem(p, q, var_index(v))
end

# Returns the pseudoquotient and the pseudoremainder; the pseudoquotient is only computed if with_quo is true
function __pseudodivrem(p::MPolyRingElem{T}, q::MPolyRingElem{T}, i::Int, with_quo::Bool) where {T <: RingElement}
  @req is_exact_type(T) "The base ring type must be an exact type"
  check_parent(p, q)
  @req i in 1:nvars(parent(p)) "Variable index out of range"
  is_zero(q) && throw(DivideError())

  deg_q = degree(q, i)
  deg_p = degree(p, i)
  quo = zero(p)

  deg_p < deg_q && return quo, deepcopy(p)
  deg_q == 0 && return (with_quo ? p * q^deg_p : quo), zero(p)

  lc_q = coeff(q, [i], [deg_q])
  v = gen(parent(p), i)

  delta = deg_p - deg_q + 1
  actual_muls = 0
  rem = deepcopy(p)

  # Pre-allocate a temporary polynomial to minimize allocations during the subtraction phase
  temp = zero(p)

  # In each step, the leading terms of lc_q * rem and term * q cancel. If lc_q has several terms, then it pays off
  # to omit them, i.e., to use q_tail instead of q and to remove the leading term of rem beforehand.
  omit_lead = length(lc_q) > 1
  q_tail = omit_lead ? q - lc_q * v^deg_q : q

  deg_rem = deg_p
  while deg_rem >= deg_q
    lc_rem = coeff(rem, [i], [deg_rem])
    d = deg_rem - deg_q
    term = is_zero(d) ? lc_rem : lc_rem * v^d # avoids a multiplication for d = 0

    if omit_lead
      rem = submul!(rem, lc_rem, v^deg_rem, temp)
    end

    rem = mul!(rem, lc_q)
    actual_muls += 1

    rem = submul!(rem, term, q_tail, temp)

    if with_quo
      quo = addmul!(term, quo, lc_q, temp) # quo * lc_q + term; must be last since it overwrites term
    end
    deg_rem = degree(rem, i) # -1 if rem is zero
  end

  if actual_muls < delta && (with_quo || !is_zero(rem))
    pad_factor = lc_q^(delta - actual_muls)
    if with_quo
      quo = mul!(quo, pad_factor)
    end
    if !is_zero(rem)
      rem = mul!(rem, pad_factor)
    end
  end

  return quo, rem
end

###############################################################################
#
#   Subresultants
#
###############################################################################

function subresultant_chain(f::MPolyRingElem{T}, g::MPolyRingElem{T}, v::MPolyRingElem{T}; algorithm::Symbol = :ducos, min_index::Int = 0) where {T <: RingElement}
  check_parent(f, v)
  return subresultant_chain(f, g, var_index(v); algorithm, min_index)
end

@doc raw"""
    subresultant_chain(f::MPolyRingElem{T}, g::MPolyRingElem{T}, i::Int; algorithm::Symbol = :ducos, min_index::Int = 0) where {T <: RingElement}
    subresultant_chain(f::MPolyRingElem{T}, g::MPolyRingElem{T}, v::MPolyRingElem{T}; algorithm::Symbol = :ducos, min_index::Int = 0) where {T <: RingElement}

Return the subresultant chain $S_{m-1}, \dots, S_0$ of $f$ and $g$ in the $i$-th variable (or the
variable $v$) of their parent ring, where $m$ is the degree of $g$ in that variable and
$\deg(f) \ge \deg(g)$ is required. Defective and identically zero subresultants are included, so the
$k$-th entry of the returned vector is $S_{m-k}$. The vector is empty if $m \le 0$.
The variable can be given either by its index $i$ or as the generator $v$ of the parent ring.

The keyword `algorithm` selects the method:
- `:ducos` (default): Ducos' optimized version of the subresultant algorithm, which requires the
  coefficients to lie in an exact integral domain.
- `:kerber`: Kerber's algorithm via leading principal minors of matrices derived from the hybrid
  Bézout matrix (see [`leading_principal_minors`](@ref)), which works over any commutative ring.

With the keyword `min_index` $= k$, where $0 \le k \le \max(0, m - 1)$, only $S_{m-1}, \dots, S_k$ are
computed and returned; both algorithms then stop early.

See also [`subresultant_top_terms`](@ref) and [`principal_subresultant_coefficients`](@ref) if only
the top coefficients of the subresultants are needed.

# Examples

```jldoctest
julia> R, (x, y) = polynomial_ring(QQ, [:x, :y])
(Multivariate polynomial ring in 2 variables over rationals, AbstractAlgebra.Generic.MPoly{Rational{BigInt}}[x, y])

julia> f = x^4 + y
x^4 + y

julia> g = x^3 + 1
x^3 + 1

julia> subresultant_chain(f, g, x)
3-element Vector{AbstractAlgebra.Generic.MPoly{Rational{BigInt}}}:
 -x + y
 x - y
 y^3 + 1

julia> subresultant_chain(f, g, 1; algorithm = :kerber)
3-element Vector{AbstractAlgebra.Generic.MPoly{Rational{BigInt}}}:
 -x + y
 x - y
 y^3 + 1

julia> subresultant_chain(f, g, x; min_index = 1)
2-element Vector{AbstractAlgebra.Generic.MPoly{Rational{BigInt}}}:
 -x + y
 x - y
```
"""
function subresultant_chain(f::MPolyRingElem{T}, g::MPolyRingElem{T}, i::Int; algorithm::Symbol = :ducos, min_index::Int = 0) where {T <: RingElement}
  _, m = __check_subresultant_args(f, g, i)
  @req algorithm in (:ducos, :kerber) "The algorithm must be :ducos or :kerber"
  @req min_index in 0:max(0, m - 1) "`min_index` must be between 0 and max(0, deg_i(g) - 1)"
  if algorithm == :ducos
    @req is_domain_type(T) "The polynomials must be elements of an integral domain"
    @req is_exact_type(T) "The polynomials must be elements of an exact domain"
  end

  m <= 0 && return elem_type(parent(f))[]
  algorithm == :kerber && return subresultant_top_terms(f, g, i, m; algorithm = :kerber, min_index)
  return __subresultant_chain_ducos(f, g, i, min_index)
end

# Returns the sum of the terms of p whose degree in the i-th variable is at least d
function __terms_of_degree_at_least(p::MPolyRingElem, i::Int, d::Int)
  d <= 0 && return p
  ctx = MPolyBuildCtx(parent(p))
  for (c, e) in zip(coefficients(p), exponent_vectors(p))
    if e[i] >= d
      push_term!(ctx, c, e)
    end
  end
  return finish(ctx)
end

# Checks the arguments of the subresultant methods and returns the degrees of f and g in the i-th variable
function __check_subresultant_args(f::MPolyRingElem, g::MPolyRingElem, i::Int)
  check_parent(f, g)
  @req i in 1:nvars(parent(f)) "Variable index out of range"
  n = degree(f, i)
  m = degree(g, i)
  @req n >= m "The degree of the first input in the specified variable must at least be that of the second input"
  return n, m
end

### Ducos Subresultants ###
# For details, see the paper 'Optimizations of the Subresultant Algorithm' by Ducos, 2000.
# DOI: 10.1016/S0022-4049(98)00081-4

# Returns S_{m-1}, ..., S_{min_index}
# Requires deg_i(f) >= deg_i(g) = m > min_index >= 0
function __subresultant_chain_ducos(f::P, g::P, i::Int, min_index::Int) where {P <: MPolyRingElem}
  m = degree(g, i)
  S = [zero(f) for _ in 1:(m - min_index)] # S[m - j] holds S_j

  d = m
  s = coeff(g, [i], [m])^(degree(f, i) - m)
  A = g
  B = pseudorem(f, -g, i)

  # Here, A is proportional to S_d, B = S_{d-1} and s is the leading coefficient of S_d
  while !is_zero(B)
    e = degree(B, i)
    S[m - d + 1] = B # S_{d-1}, which is defective if e < d - 1
    e < min_index && break # S_e is not needed
    if d - e > 1
      C = __lazard_se(A, B, s, i)
      S[m - e] = C # regular S_e
    else
      C = B # S_{d-1} is regular
    end
    e == min_index && break

    # B is proportional to C = S_e, but usually smaller if d - e > 1
    A, B = B, __ducos_s_e_minus_1(A, B, C, s, i)
    d = e
    s = coeff(C, [i], [e])
  end

  return S
end

# Dichotomous Lazard: returns S_e for B = S_{d-1} and s = lc(S_d), where d = deg_i(A) and e = deg_i(B)
# Requires d - e >= 2
function __lazard_se(A::P, B::P, s::P, i::Int) where {P <: MPolyRingElem}
  e = degree(B, i)
  n = degree(A, i) - e - 1

  c_d_1 = coeff(B, [i], [e])
  c = c_d_1

  temp = zero(A)

  # Dichotomous powering, starting below the leading binary digit of n
  a = prevpow(2, n)
  while a > 1
    a >>= 1
    c = divexact(mul!(temp, c, c), s)
    if (n & a) != 0
      c = divexact(mul!(temp, c, c_d_1), s)
    end
  end

  return divexact(mul!(temp, c, B), s)
end

# Returns S_{e-1} for A proportional to S_d, B = S_{d-1}, C = S_e and s = lc(S_d)
# Requires deg_i(A) = d > deg_i(B) = e >= 1
function __ducos_s_e_minus_1(A::P, B::P, C::P, s::P, i::Int) where {P <: MPolyRingElem}
  d = degree(A, i)
  e = degree(B, i)
  v = gen(parent(A), i)
  v_e = v^e
  lc_A = coeff(A, [i], [d])
  c_d_1 = coeff(B, [i], [e])
  s_e = C === B ? c_d_1 : coeff(C, [i], [e]) # C === B if d - e == 1, see __subresultant_chain_ducos

  # Let H_j be the remainder of s_e * v^j modulo B over the fraction field of the coefficients.
  # Then D is the sum of a_j * H_j for j < d divided by lc_A, where a_j is the coefficient of v^j in A.
  D = zero(parent(A))
  temp = zero(parent(A))

  # H_j has degree < e for j >= e, as the terms of degree e cancel. We omit them, i.e., we use B_tail instead of B.
  B_tail = B - c_d_1 * v_e
  H = s_e * v_e - C # H_e

  # H_j = s_e * v^j for j < e, so these j contribute s_e * A_low to D, where A_low are the terms of A of degree < e.
  # The loop removes the terms of degree e, ..., d - 1 from A_low and adds their contributions a_j * H_j to D.
  A_low = A - lc_A * v^d

  for j in e:(d - 1)
    if j > e
      H = mul!(H, H, v)
      cf = coeff(H, [i], [e])
      if !is_zero(cf)
        H = sub!(H, cf * v_e)
        H = sub!(H, divexact(mul!(temp, cf, B_tail), c_d_1))
      end
    end

    c_Aj = coeff(A, [i], [j])
    if !is_zero(c_Aj)
      A_low = submul!(A_low, c_Aj, v^j, temp)
      D = addmul!(D, c_Aj, H, temp)
    end
  end

  D = divexact(addmul!(D, s_e, A_low, temp), lc_A)

  # S_{e-1} = (-1)^(d - e + 1) * (c_d_1 * (v * H_{d-1} + D) - cf * B) / s, where cf is the coefficient of v^e
  # in v * H_{d-1}. As above, the terms c_d_1 * cf * v^e of both products cancel, so we omit them.
  H = mul!(H, H, v)
  cf = coeff(H, [i], [e])
  H = sub!(H, cf * v_e)

  val = c_d_1 * add!(D, H)
  val = divexact(submul!(val, cf, B_tail, temp), s)

  return is_odd(d - e + 1) ? -val : val
end

### Kerber Subresultants ###
# For details, see the paper 'Division-Free Computation of Subresultants Using Bezout Matrices' by Kerber, 2009.
# DOI: 10.1080/00207160802460595

function subresultant_top_terms(f::MPolyRingElem{T}, g::MPolyRingElem{T}, v::MPolyRingElem{T}, s::Int; algorithm::Symbol = :kerber, min_index::Int = 0) where {T <: RingElement}
  check_parent(f, v)
  return subresultant_top_terms(f, g, var_index(v), s; algorithm, min_index)
end

@doc raw"""
    subresultant_top_terms(f::MPolyRingElem{T}, g::MPolyRingElem{T}, i::Int, s::Int; algorithm::Symbol = :kerber, min_index::Int = 0) where {T <: RingElement}
    subresultant_top_terms(f::MPolyRingElem{T}, g::MPolyRingElem{T}, v::MPolyRingElem{T}, s::Int; algorithm::Symbol = :kerber, min_index::Int = 0) where {T <: RingElement}

Return the sequence of subresultants $S_{m-1}, \dots, S_0$ of $f$ and $g$ in the $i$-th variable
(or the variable $v$) of their parent ring, each $S_j$ truncated to its terms of degree at least
$\max(0, j - s + 1)$ in that variable, i.e. to its top $s$ coefficients with respect to that variable.

Here $m$ is the degree of $g$ in that variable, and $\deg(f) \ge \deg(g)$ and $1 \le s \le \max(1, m)$
are required. Defective and identically zero subresultants are included; for $s = m$ this is the
subresultant chain (see [`subresultant_chain`](@ref)). The vector is empty if $m \le 0$.
The variable can be given either by its index $i$ or as the generator $v$ of the parent ring.

The keyword `algorithm` selects the method:
- `:kerber` (default): Kerber's algorithm via leading principal minors of matrices derived from the
  hybrid Bézout matrix (see [`leading_principal_minors`](@ref)), which works over any commutative
  ring and only computes the requested terms.
- `:ducos`: the subresultant chain by Ducos' algorithm (see [`subresultant_chain`](@ref)), truncated
  afterwards, which requires the coefficients to lie in an exact integral domain.

With the keyword `min_index` $= k$, where $0 \le k \le \max(0, m - 1)$, only the truncations of
$S_{m-1}, \dots, S_k$ are computed and returned.

# Examples

```jldoctest
julia> R, (x, y) = polynomial_ring(QQ, [:x, :y])
(Multivariate polynomial ring in 2 variables over rationals, AbstractAlgebra.Generic.MPoly{Rational{BigInt}}[x, y])

julia> f = x^4 + y
x^4 + y

julia> g = x^3 + 1
x^3 + 1

julia> subresultant_top_terms(f, g, x, 1)
3-element Vector{AbstractAlgebra.Generic.MPoly{Rational{BigInt}}}:
 0
 x
 y^3 + 1

julia> subresultant_top_terms(f, g, x, 2)
3-element Vector{AbstractAlgebra.Generic.MPoly{Rational{BigInt}}}:
 -x
 x - y
 y^3 + 1

julia> subresultant_top_terms(f, g, x, 2; min_index = 1)
2-element Vector{AbstractAlgebra.Generic.MPoly{Rational{BigInt}}}:
 -x
 x - y

julia> subresultant_top_terms(f, g, 1, 2; algorithm = :ducos)
3-element Vector{AbstractAlgebra.Generic.MPoly{Rational{BigInt}}}:
 -x
 x - y
 y^3 + 1
```
"""
function subresultant_top_terms(f::MPolyRingElem{T}, g::MPolyRingElem{T}, i::Int, s::Int; algorithm::Symbol = :kerber, min_index::Int = 0) where {T <: RingElement}
  n, m = __check_subresultant_args(f, g, i)
  R = parent(f)
  @req algorithm in (:ducos, :kerber) "The algorithm must be :ducos or :kerber"
  @req s in 1:max(1, m) "The number of top terms s must be between 1 and max(1, deg_i(g))"
  @req min_index in 0:max(0, m - 1) "`min_index` must be between 0 and max(0, deg_i(g) - 1)"
  if algorithm == :ducos
    @req is_domain_type(T) "The polynomials must be elements of an integral domain"
    @req is_exact_type(T) "The polynomials must be elements of an exact domain"
  end
  m <= 0 && return elem_type(R)[]

  if algorithm == :ducos
    # The k-th entry is S_j with j = m - k; keep its terms of degree at least j - s + 1
    chain = __subresultant_chain_ducos(f, g, i, min_index)
    return elem_type(R)[__terms_of_degree_at_least(chain[k], i, m - k - s + 1) for k in eachindex(chain)]
  end

  # Reference: M. Kerber (2009), Algorithm 4.1 (SubresViaBezout)
  H = __kerber_H_matrix(f, g, i)
  negate = __kerber_reverse_top_rows!(H, n - m)
  minors_map = Vector{Vector{elem_type(R)}}(undef, s)

  N = n - min_index # S_{m-1}, ..., S_{min_index} only depend on the leading principal minors up to order N
  for j in 1:s
    if j == 1 && s == 1 # S_{1,1}(H) = H, so avoid copying H
      minors_map[j] = leading_principal_minors(@view H[1:N, 1:N])
    else
      minors_map[j] = leading_principal_minors(__kerber_S_matrix(H, j, s, N))
    end
  end

  res = Vector{elem_type(R)}(undef, m - min_index)

  x = gen(R, i)
  x_powers = Vector{elem_type(R)}(undef, m)
  x_powers[1] = one(R)
  for d in 1:(m - 1)
    x_powers[d + 1] = x_powers[d] * x
  end

  temp = zero(R)
  for k in (n - m + 1):(n - min_index)
    poly = zero(R)
    max_t = min(s - 1, n - k)

    for t in 0:max_t
      j_rep = mod1(k + t, s)
      minor_val = minors_map[j_rep][k]
      if !is_zero(minor_val)
        if n == k + t # x_powers[1] = 1, so no multiplication needed
          poly = add!(poly, minor_val)
        else
          poly = addmul!(poly, minor_val, x_powers[n - k - t + 1], temp)
        end
      end
    end

    if xor(k % 4 in (2, 3), negate) # signs are determined mod 4 (cf. discriminants)
      poly = -poly
    end
    res[k - n + m] = poly
  end

  return res
end

function principal_subresultant_coefficients(f::MPolyRingElem{T}, g::MPolyRingElem{T}, v::MPolyRingElem{T}; algorithm::Symbol = :kerber, min_index::Int = 0) where {T <: RingElement}
  check_parent(f, v)
  return principal_subresultant_coefficients(f, g, var_index(v); algorithm, min_index)
end

@doc raw"""
    principal_subresultant_coefficients(f::MPolyRingElem{T}, g::MPolyRingElem{T}, i::Int; algorithm::Symbol = :kerber, min_index::Int = 0) where {T <: RingElement}
    principal_subresultant_coefficients(f::MPolyRingElem{T}, g::MPolyRingElem{T}, v::MPolyRingElem{T}; algorithm::Symbol = :kerber, min_index::Int = 0) where {T <: RingElement}

Return the principal subresultant coefficients $\operatorname{sres}_{m-1}(f, g), \dots, \operatorname{sres}_0(f, g)$
of $f$ and $g$ in the $i$-th variable (or the variable $v$) of their parent ring, where $m$ is the
degree of $g$ in that variable and $\deg(f) \ge \deg(g)$ is required. Each entry
$\operatorname{sres}_j(f, g)$ is the coefficient of $x_i^j$ in the $j$-th subresultant $S_j$.
Equivalently, these are the coefficients $\operatorname{sres}_j(f, g)$ of the top terms
$\operatorname{sres}_j(f, g) x_i^j$ returned by [`subresultant_top_terms`](@ref) for $s = 1$. The vector is empty
if $m \le 0$.
The variable can be given either by its index $i$ or as the generator $v$ of the parent ring.

The keyword `algorithm` selects the method:
- `:kerber` (default): Kerber's algorithm via leading principal minors of a matrix derived from the
  hybrid Bézout matrix (see [`leading_principal_minors`](@ref)), which works over any commutative ring.
- `:ducos`: coefficients of the subresultant chain by Ducos' algorithm (see [`subresultant_chain`](@ref)),
  which requires the coefficients to lie in an exact integral domain.

With the keyword `min_index` $= k$, where $0 \le k \le \max(0, m - 1)$, only
$\operatorname{sres}_{m-1}(f, g), \dots, \operatorname{sres}_k(f, g)$ are computed and returned.

# Examples

```jldoctest
julia> R, (x, y) = polynomial_ring(QQ, [:x, :y])
(Multivariate polynomial ring in 2 variables over rationals, AbstractAlgebra.Generic.MPoly{Rational{BigInt}}[x, y])

julia> f = x^4 + y
x^4 + y

julia> g = x^3 + 1
x^3 + 1

julia> principal_subresultant_coefficients(f, g, x)
3-element Vector{AbstractAlgebra.Generic.MPoly{Rational{BigInt}}}:
 0
 1
 y^3 + 1

julia> principal_subresultant_coefficients(f, g, 1; min_index = 1)
2-element Vector{AbstractAlgebra.Generic.MPoly{Rational{BigInt}}}:
 0
 1
```
"""
function principal_subresultant_coefficients(f::MPolyRingElem{T}, g::MPolyRingElem{T}, i::Int; algorithm::Symbol = :kerber, min_index::Int = 0) where {T <: RingElement}
  n, m = __check_subresultant_args(f, g, i)
  R = parent(f)
  @req algorithm in (:ducos, :kerber) "The algorithm must be :ducos or :kerber"
  @req min_index in 0:max(0, m - 1) "`min_index` must be between 0 and max(0, deg_i(g) - 1)"

  if algorithm == :ducos
    chain = subresultant_chain(f, g, i; algorithm, min_index)
    return elem_type(R)[coeff(chain[k], [i], [m - k]) for k in eachindex(chain)]
  end

  m <= 0 && return elem_type(R)[]

  # For s = 1, Kerber's matrix S_{1,1}(H) is H itself
  H = __kerber_H_matrix(f, g, i)
  negate = __kerber_reverse_top_rows!(H, n - m)
  N = n - min_index
  minors = leading_principal_minors(@view H[1:N, 1:N])

  res = Vector{elem_type(R)}(undef, m - min_index)
  for k in (n - m + 1):N
    val = minors[k]
    if !is_zero(val) && xor(k % 4 in (2, 3), negate)
      val = -val
    end
    res[k - n + m] = val
  end

  return res
end

# The first p = n - m rows of H hold shifted coefficients of g, so the leading minors of H of
# order k < p are zero and fraction-free elimination has to move columns. Reversing these rows
# makes the leading p x p block triangular, which avoids this, and multiplies the leading minors
# of order k >= p by (-1)^div(p, 2).
# Returns whether the sign changes.
function __kerber_reverse_top_rows!(H::MatElem, p::Int)
  for r in 1:div(p, 2)
    swap_rows!(H, r, p + 1 - r)
  end
  return is_odd(div(p, 2))
end

# Reference: M. Kerber (2009), Definition 2.5 & Theorem 2.6
# Returns the matrix H = J_n * HBez(f, g) (line 3 in Algorithm 4.1)
function __kerber_H_matrix(f::P, g::P, i::Int) where {P <: MPolyRingElem}
  R = parent(f)
  f_coeffs = coefficients(f, i)
  g_coeffs = coefficients(g, i)
  n = length(f_coeffs) - 1
  m = length(g_coeffs) - 1

  H = zero_matrix(R, n, n)

  # Rows 1 to n - m of H (the bottom n - m rows of HBez(f, g), reversed by J_n) hold shifted coefficients of g
  for r in (m + 1):n
    row_H = n - r + 1
    shift = n - r
    for j in 0:m
      c = g_coeffs[j + 1]
      if !is_zero(c)
        col_H = n - (j + shift)
        H[row_H, col_H] = c
      end
    end
  end

  # Rows n - m + 1 to n of H (the top m rows of HBez(f, g), reversed by J_n) hold the coefficients of the
  # polynomials H_idx, computed via H_{idx}(x) = x*H_{idx-1}(x) + f_{n-idx+1}*x^(n-m)*g(x) - g_{m-idx+1}*f(x)
  h_coeffs = [zero(R) for _ in 1:n]
  temp = zero(R)
  shift_nm = n - m

  for idx in 1:m
    f_lead = f_coeffs[n - idx + 2] # f_{n - idx + 1}
    g_lead = g_coeffs[m - idx + 2] # g_{m - idx + 1}

    for p in (n - 1):-1:0
      acc = zero(R)
      if p > 0 && !is_zero(h_coeffs[p])
        acc = add!(acc, h_coeffs[p])
      end
      if !is_zero(g_lead)
        fp = f_coeffs[p + 1]
        if !is_zero(fp)
          acc = submul!(acc, g_lead, fp, temp)
        end
      end
      if p >= shift_nm && !is_zero(f_lead)
        gp = g_coeffs[p - shift_nm + 1]
        if !is_zero(gp)
          acc = addmul!(acc, f_lead, gp, temp)
        end
      end
      h_coeffs[p + 1] = acc
    end

    row_H = n - m + idx
    for p in 0:(n - 1)
      c = h_coeffs[p + 1]
      if !is_zero(c)
        H[row_H, n - p] = c
      end
    end
  end

  return H
end

# Reference: M. Kerber (2009), Definitions 4.1 & 4.2
# Returns the leading N x N block of the matrix S_{j,s}(A) from Definition 4.2 (2) (line 4 of Algorithm 4.1),
# by default the whole matrix. Callers that only need the leading principal minors up to order N (e.g. with
# min_index > 0) thus avoid copying and negating the remaining entries.
function __kerber_S_matrix(A::MatElem{T}, j::Int, s::Int, N::Int = nrows(A)) where {T <: RingElement}
  n = nrows(A)
  N_js = div(n - j, s)

  dim_S = min(N, j + s * N_js)
  R = base_ring(A)
  S_mat = zero_matrix(R, dim_S, dim_S)

  S_col = 1

  for block in 0:N_js
    S_col > dim_S && break
    pivot_col = j + s * block

    # 1. Pivot column of the block (positive)
    for row in 1:dim_S
      entry = A[row, pivot_col]
      if !is_zero(entry)
        S_mat[row, S_col] = entry
      end
    end
    S_col += 1

    # 2. Trailing columns of the block (negated, in increasing order)
    first_col = max(1, pivot_col - s + 1)
    for col in first_col:(pivot_col - 1)
      S_col > dim_S && break
      for row in 1:dim_S
        entry = A[row, col]
        if !is_zero(entry)
          S_mat[row, S_col] = -entry
        end
      end
      S_col += 1
    end
  end

  return S_mat
end

###############################################################################
#
#   Univariate polynomials
#
###############################################################################

@doc raw"""
    to_univariate(R::PolyRing{T}, p::MPolyRingElem{T}) where T <: RingElement

Assuming the polynomial $p$ is actually a univariate polynomial, convert the
polynomial to a univariate polynomial in the given univariate polynomial ring
$R$. An exception is raised if the polynomial $p$ involves more than one
variable.

# Examples

```jldoctest
julia> R, (x, y) = polynomial_ring(ZZ, [:x, :y])
(Multivariate polynomial ring in 2 variables over integers, AbstractAlgebra.Generic.MPoly{BigInt}[x, y])

julia> S, z = polynomial_ring(ZZ, :z)
(Univariate polynomial ring in z over integers, z)

julia> f = 2x^5 + 3x^4 - 2x^2 - 1
2*x^5 + 3*x^4 - 2*x^2 - 1

julia> g = to_univariate(S, f)
2*z^5 + 3*z^4 - 2*z^2 - 1
```
"""
function to_univariate(R::PolyRing{T}, p::MPolyRingElem{T}) where T <: RingElement
   if is_zero(p)
      zero(R)
   elseif is_constant(p)
      return R(leading_coefficient(p))
   end
   return R(coefficients_of_univariate(p))
end

@doc raw"""
    to_univariate(p::MPolyRingElem)

Assuming the polynomial $p$ is actually a univariate polynomial in the
variable $x$, convert the polynomial to a univariate polynomial in a
univariate polynomial ring over the same base ring in the variable $x$.
If $p$ is constant, it is considered to be a polynomial in the first
variable of its parent. An exception is raised if the polynomial $p$
involves more than one variable or if its parent has no variables.
"""
function to_univariate(p::MPolyRingElem)
   S = parent(p)
   iszero(ngens(S)) && error("Parent has no variables.")
   is_uni, var = is_univariate_with_data(p)
   is_uni || error("Polynomial is not univariate.")
   if iszero(var)
      var = 1
   end
   x = symbols(S)[var]
   R, _ = base_ring(S)[x]
   return to_univariate(R, p)
end

@doc raw"""
    is_univariate_with_data(p::MPolyRingElem)

Returns `(true, i)` if $p$ is a univariate polynomial in the `i`-th variable
of its parent i.e. involves exactly one variable. If $p$ is constant,
`(true, 0)` is returned. Otherwise `(false, 0)` is returned. The result
depends on the terms of the polynomial, not simply on the number of
variables in the polynomial ring.
"""
function is_univariate_with_data(p::MPolyRingElem{T}) where T <: RingElement
   if is_constant(p)
      return true, 0
   end
   var = -1
   for v in exponent_vectors(p)
      n = count(x -> x != 0, v)
      if n > 1
         return false, 0
      elseif n == 1
         if var == -1
            var = findfirst(x -> x != 0, v)::Int  # can't be nothing
         elseif v[var] == 0
            return false, 0
         end
      end
   end
   return true, var
end

@doc raw"""
    is_univariate(p::MPolyRingElem)

Returns `true` if $p$ is a univariate polynomial, i.e. involves at most one
variable (thus constant polynomials are considered univariate), and `false`
otherwise. The result depends on the terms of the polynomial, not simply on
the number of variables in the polynomial ring.
"""
function is_univariate(p::MPolyRingElem{T}) where T <: RingElement
   return is_univariate_with_data(p)[1]
end

@doc raw"""
    is_univariate(R::MPolyRing)

Returns `true` if $R$ is a univariate polynomial ring, i.e. has exactly one
variable, and `false` otherwise.
"""
function is_univariate(R::MPolyRing{T}) where T <: RingElement
   return nvars(R) == 1
end

@doc raw"""
    coefficients_of_univariate(p::MPolyRingElem)

Return the coefficients of p, which is assumed to be univariate,
as an array in ascending order.
"""
function coefficients_of_univariate(p::MPolyRingElem{T},
                                    check_univariate::Bool=true) where T
   R = coefficient_ring(p)
   coeffs = Vector{T}(undef, 0)
   var_index = -1
   for (c, v) in zip(coefficients(p), exponent_vectors(p))
      e = 0
      if var_index < 0
         for i in 1:length(v)
            if v[i] != 0
               e = v[i]
               var_index = i
               break
            end
         end
      else
         e = v[var_index]
      end

      while length(coeffs) <= e
         push!(coeffs, zero(R))
      end
      coeffs[1 + e] = c

      if check_univariate
         for i in 1:length(v)
            if i != var_index && v[i] != 0
               error("Polynomial is not univariate.")
            end
         end
      end
   end
   return coeffs
end

###############################################################################
#
#   As univariate polynomials
#
###############################################################################

@doc raw"""
    coefficients(f::MPolyRingElem, i::Int)

Return the coefficients of `f` when viewed as a univariate polynomial in the `i`-th
variable.
"""
function coefficients(f::MPolyRingElem, i::Int)
   d = degree(f, i)
   cf = [MPolyBuildCtx(parent(f)) for j = 0:d]
   for (c, e) = zip(coefficients(f), exponent_vectors(f))
      a = e[i]
      e[i] = 0
      push_term!(cf[a+1], c, e)
   end
   return map(finish, cf)
end

#check with Nemo/ Dan if there are better solutions
#the block is also not used here I think
#functionality to view mpoly as upoly in variable `i`, so the
#coefficients are mpoly's without variable `i`.
@doc raw"""
    leading_coefficient(f::MPolyRingElem, i::Int)

Return the leading coefficient of `f` when viewed as a univariate polynomial in the `i`-th
variable.
"""
function leading_coefficient(f::MPolyRingElem, i::Int)
   g = MPolyBuildCtx(parent(f))
   d = degree(f, i)
   for (c, e) = zip(coefficients(f), exponent_vectors(f))
      if e[i] == d
         e[i] = 0
         push_term!(g, c, e)
      end
   end
   return finish(g)
end

@doc raw"""
    content(f::MPolyRingElem, i::Int)

Return the content of `f` as a polynomial in the variable `i`, i.e. the gcd of
all the coefficients when viewed as univariate polynomial in `i`.
"""
function content(f::MPolyRingElem, i::Int)
   z = zero(parent(f))
   for c in coefficients(f, i)
      z = gcd!(z, c)
   end
   return z
end

################################################################################
#
#  Change base ring
#
################################################################################

function _change_mpoly_ring(R, Rx, cached)
   P, _ = polynomial_ring(R, map(string, symbols(Rx)); internal_ordering = internal_ordering(Rx), cached = cached)
   return P
end

@doc raw"""
    change_base_ring(R::Ring, p::MPolyRingElem{<: RingElement}; parent::MPolyRing, cached::Bool=true)

Return the polynomial obtained by coercing the non-zero coefficients of `p`
into `R`.

If the optional `parent` keyword is provided, the polynomial will be an
element of `parent`. The caching of the parent object can be controlled
via the `cached` keyword argument.

# Examples

```jldoctest
julia> R, (x, y) = polynomial_ring(ZZ, [:x, :y])
(Multivariate polynomial ring in 2 variables over integers, AbstractAlgebra.Generic.MPoly{BigInt}[x, y])

julia> fz = x^2*y^2 + x + 1
x^2*y^2 + x + 1

julia> fq = change_base_ring(QQ, fz)
x^2*y^2 + x + 1
```
"""
function change_base_ring(R::Ring, p::MPolyRingElem{T}; cached::Bool=true, parent::MPolyRing = _change_mpoly_ring(R, parent(p), cached)) where {T <: RingElement}
   base_ring(parent) != R && error("Base rings do not match.")
   return _map(R, p, parent)
end

@doc raw"""
    change_coefficient_ring(R::Ring, p::MPolyRingElem{<: RingElement}; parent::MPolyRing, cached::Bool=true)

Return the polynomial obtained by coercing the non-zero coefficients of `p`
into `R`.

If the optional `parent` keyword is provided, the polynomial will be an
element of `parent`. The caching of the parent object can be controlled
via the `cached` keyword argument.

# Examples

```jldoctest
julia> R, (x, y) = polynomial_ring(ZZ, [:x, :y])
(Multivariate polynomial ring in 2 variables over integers, AbstractAlgebra.Generic.MPoly{BigInt}[x, y])

julia> change_coefficient_ring(QQ, x^2*y^2 + x + 1)
x^2*y^2 + x + 1
```
"""
function change_coefficient_ring(R::Ring, p::MPolyRingElem{T}; cached::Bool=true, parent::MPolyRing = _change_mpoly_ring(R, parent(p), cached)) where {T <: RingElement}
  return change_base_ring(R, p, cached = cached, parent = parent)
end

################################################################################
#
#  Map
#
################################################################################

@doc raw"""
    map_coefficients(f, p::MPolyRingElem{<: RingElement}; parent::MPolyRing)

Transform the polynomial `p` by applying `f` on each non-zero coefficient.

If the optional `parent` keyword is provided, the polynomial will be an
element of `parent`. The caching of the parent object can be controlled
via the `cached` keyword argument.
"""
function map_coefficients(f::T, p::MPolyRingElem; cached::Bool = true, parent::MPolyRing = _change_mpoly_ring(parent(f(zero(base_ring(p)))), parent(p), cached)) where {T}
   return _map(f, p, parent)
end

function _map(g::T, p::MPolyRingElem, Rx) where {T}
   cvzip = zip(coefficients(p), exponent_vectors(p))
   M = Generic.MPolyBuildCtx(Rx)
   for (c, v) in cvzip
      push_term!(M, g(c), v)
   end

   return finish(M)
end

###############################################################################
#
#  Universal polynomial ring methods
#
###############################################################################

@doc raw"""
    _upgrade(p::MPolyRingElem{T}, R::MPolyRing{T}) where {T}

Return an element of `R` which is obtained from `p` by mapping the $i$-th variable
of `parent(p)` to the $i$-th variable of `R`.
For this to work, `R` needs to have at least as many variables as `parent(p)`.
"""
function _upgrade(p::MPolyRingElem{T}, R::MPolyRing{T}) where {T}
   n = nvars(R) - nvars(parent(p))
   n < 0 && error("Too few variables")
   ctx = MPolyBuildCtx(R)
   v0 = zeros(Int, n)
   for (c, v) in zip(coefficients(p), exponent_vectors(p))
      push_term!(ctx, c, vcat(v, v0))
   end
   return finish(ctx)
end

@doc raw"""
    _add_gens(R::MPolyRing, varnames::Vector{Symbol})

Return a new uncached multivariate polynomial ring which has the same properties
as `R` but `varnames` as additional generators.
"""
function _add_gens(R::MPolyRing, varnames::Vector{Symbol})
   return poly_ring(base_ring(R), vcat(symbols(R), varnames); internal_ordering=internal_ordering(R))
end

###############################################################################
#
#  Factorization
#
###############################################################################

function factor_squarefree(f::MPolyRingElem{<: FieldElement})
  if characteristic(coefficient_ring(f)) == 0
    return MPolyFactor.mfactor_squarefree_char_zero(f)
  else
    throw(NotImplementedError(:factor_squarefree, f))
  end
end

function factor(f::MPolyRingElem{<: FieldElement})
  if characteristic(coefficient_ring(f)) == 0
    return MPolyFactor.mfactor_char_zero(f)
  else
    throw(NotImplementedError(:factor, f))
  end
end

###############################################################################
#
#   Parent object overload (with coercion)
#
###############################################################################

function (S::MPolyRing)(b::Vector, m::Vector{Vector{T}}) where {T}
   R = base_ring(S)
   return S(map(R, b)::Vector{elem_type(R)}, m)
end

###############################################################################
#
#   Random elements
#
###############################################################################

function rand_ordering(rng::AbstractRNG=Random.default_rng())
   i = rand(rng, 1:3)
   if i == 1
      return :lex
   elseif i == 2
      return :deglex
   else
      return :degrevlex
   end
end

RandomExtensions.maketype(S::MPolyRing, _, _, _) = elem_type(S)

function RandomExtensions.make(S::MPolyRing, term_range::UnitRange{Int},
                               exp_bound::UnitRange{Int}, vs...)
   R = base_ring(S)
   if length(vs) == 1 && elem_type(R) == Random.gentype(vs[1])
      Make(S, term_range, exp_bound, vs[1])
   else
      Make(S, term_range, exp_bound, make(R, vs...))
   end
end

function rand(rng::AbstractRNG, sp::SamplerTrivial{<:Make4{
                 <:RingElement,<:MPolyRing,UnitRange{Int},UnitRange{Int}}})
   S, term_range, exp_bound, v = sp[][1:end]
   f = S()
   g = gens(S)
   R = base_ring(S)
   for i = 1:rand(rng, term_range)
      term = S(1)
      for j = 1:length(g)
         term *= g[j]^rand(rng, exp_bound)
      end
      term *= rand(rng, v)
      f += term
   end
   return f
end

function rand(rng::AbstractRNG, S::MPolyRing,
              term_range::UnitRange{Int}, exp_bound::UnitRange{Int}, v...)
   rand(rng, make(S, term_range, exp_bound, v...))
end

function rand(S::MPolyRing, term_range::UnitRange{Int}, exp_bound::UnitRange{Int}, v...)
   rand(Random.default_rng(), S, term_range, exp_bound, v...)
end

###############################################################################
#
#   Conformance test element generation
#
###############################################################################

function ConformanceTests.generate_element(Rx::MPolyRing)
  R = base_ring(Rx)
  num_gens = ngens(Rx)
  iszero(num_gens) && return Rx(ConformanceTests.generate_element(R))
  len_bound = 8
  exp_bound = rand(1:5)
  len = rand(0:len_bound)
  coeffs = elem_type(R)[ConformanceTests.generate_element(R) for _ in 1:len]
  exps = [[rand(0:exp_bound) for _ in 1:num_gens] for _ in 1:len]
  return Rx(coeffs, exps)
end

###############################################################################
#
#   polynomial_ring constructor
#
###############################################################################

@doc raw"""
    polynomial_ring(R::Ring, varnames::Vector{Symbol}; cached=true, internal_ordering=:lex)

Given a coefficient ring `R` and variable names, say `varnames = [:x1, :x2, ...]`,
return a tuple `S, [x1, x2, ...]` of the polynomial ring $S = R[x1, x2, \dots]$
and its generators $x1, x2, \dots$.

By default (`cached=true`), the output `S` will be cached, i.e. if
`polynomial_ring` is invoked again with the same arguments, the same
(*identical*) ring is returned. Setting `cached` to `false` ensures a distinct
new ring is returned, and will also prevent it from being cached.

The monomial ordering used for the internal storage of polynomials in `S` can be
set with `internal_ordering` and must be one of `:lex`, `:deglex` or `:degrevlex`.

See also: [`polynomial_ring(::Ring, ::Vararg)`](@ref), [`@polynomial_ring`](@ref).

# Examples

```jldoctest
julia> S, generators = polynomial_ring(ZZ, [:x, :y, :z])
(Multivariate polynomial ring in 3 variables over integers, AbstractAlgebra.Generic.MPoly{BigInt}[x, y, z])
```
"""
function polynomial_ring(R::Ring, s::Vector{Symbol}; cached::Bool=true, kw...)
   S = poly_ring(R, s; cached, kw...)
   (S, gens(S))
end

@varnames_interface polynomial_ring(R::Ring, s)

"""
    polynomial_ring(R::Ring, varnames...; cached=true, internal_ordering=:lex)
    polynomial_ring(R::Ring, varnames::Tuple; cached=true, internal_ordering=:lex)

Like [`polynomial_ring(::Ring, ::Vector{Symbol})`](@ref) with more ways to give
`varnames` as specified in [`variable_names`](@ref).

Return a tuple `S, generators...` with `generators[i]` corresponding to `varnames[i]`.

!!! note
    In the first method, `varnames` must not be empty, and if it consists of
    only one name, the univariate [`polynomial_ring(R::NCRing, s::VarName)`](@ref)
    method is called instead.

# Examples

```jldoctest
julia> S, (a, b, c) = polynomial_ring(ZZ, [:a, :b, :c])
(Multivariate polynomial ring in 3 variables over integers, AbstractAlgebra.Generic.MPoly{BigInt}[a, b, c])

julia> S, x, y = polynomial_ring(ZZ, :x => (1:2, 1:2), :y => 1:3);

julia> S
Multivariate polynomial ring in 7 variables x[1, 1], x[2, 1], x[1, 2], x[2, 2], ..., y[3]
  over integers

julia> x
2×2 Matrix{AbstractAlgebra.Generic.MPoly{BigInt}}:
 x[1, 1]  x[1, 2]
 x[2, 1]  x[2, 2]

julia> y
3-element Vector{AbstractAlgebra.Generic.MPoly{BigInt}}:
 y[1]
 y[2]
 y[3]
```
"""
polynomial_ring(R::Ring, varnames...)

@doc raw"""
    polynomial_ring(R::Ring, n::Int, s::Symbol=:x; cached=true, internal_ordering=:lex)

Same as [`polynomial_ring(::Ring, ["s$i" for i in 1:n])`](@ref polynomial_ring(::Ring, ::Vector{Symbol})).

# Examples

```jldoctest
julia> S, x = polynomial_ring(ZZ, 3)
(Multivariate polynomial ring in 3 variables over integers, AbstractAlgebra.Generic.MPoly{BigInt}[x1, x2, x3])
```
"""
polynomial_ring(R::Ring, n::Int, s::Symbol=:x)

"""
    @polynomial_ring(R::Ring, varnames...; cached=true, internal_ordering=:lex)

Return polynomial ring from [`polynomial_ring(::Ring, ::Vararg)`](@ref) and
introduce the generators into the current scope.

# Examples

```jldoctest
julia> S = @polynomial_ring(ZZ, "x#" => (1:2, 1:2), "y#" => 1:3)
Multivariate polynomial ring in 7 variables x11, x21, x12, x22, ..., y3
  over integers

julia> x11, x21, x12, x22
(x11, x21, x12, x22)

julia> y1, y2, y3
(y1, y2, y3)

julia> (S, [x11 x12; x21 x22], [y1, y2, y3]) == polynomial_ring(ZZ, "x#" => (1:2, 1:2), "y#" => 1:3)
true
```
"""
:(@polynomial_ring)

"""
    poly_ring(R::Ring, s::Vector{Symbol}; internal_ordering::Symbol=:lex, cached::Bool=false)

Like [`polynomial_ring(R::Ring, s::Vector{Symbol})`](@ref) but return only the
multivariate polynomial ring. Moreover, the default value for `cached` is `false`,
not `true`.

This function is part of the internal interface for polynomial rings.
User code should normally not need to invoke it.
"""
poly_ring(R::T, s::Vector{Symbol}; internal_ordering::Symbol=:lex, cached::Bool=false) where T<:Ring =
   mpoly_ring_type(T)(R, s, internal_ordering, cached)
