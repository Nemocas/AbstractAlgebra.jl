###############################################################################
#
#   ModuleHomomorphism.jl : Generic homomorphisms of free/sub/quotient modules
#
###############################################################################

###############################################################################
#
#   Basic manipulation
#
###############################################################################

domain(f::ModuleHomomorphism) = f.domain
codomain(f::ModuleHomomorphism) = f.codomain
image_fn(f::ModuleHomomorphism) = f.image_fn
matrix(f::ModuleHomomorphism) = f.matrix

domain(f::ModuleIsomorphism) = f.domain
codomain(f::ModuleIsomorphism) = f.codomain
image_fn(f::ModuleIsomorphism) = f.image_fn
inverse_image_fn(f::ModuleIsomorphism) = f.inverse_image_fn
matrix(f::ModuleIsomorphism) = f.matrix
inverse_mat(f::ModuleIsomorphism) = f.inverse_matrix

###############################################################################
#
#   Unary operators
#
###############################################################################

Base.:-(a::ModuleHomomorphism) = hom(domain(a), codomain(a), -matrix(a))

###############################################################################
#
#   Binary operators
#
###############################################################################

Base.:*(a::T, b::ModuleHomomorphism{T}) where {T <: RingElement} = hom(domain(b), codomain(b), a * matrix(b))
Base.:*(a::T, b::ModuleIsomorphism{T}) where {T <: RingElement} = hom(domain(b), codomain(b), a * matrix(b))
Base.:+(a::ModuleHomomorphism, b::ModuleHomomorphism) = hom(domain(a), codomain(a), matrix(a) + matrix(b))
Base.:-(a::ModuleHomomorphism, b::ModuleHomomorphism) = hom(domain(a), codomain(a), matrix(a) - matrix(b))

function AbstractAlgebra.compose(f::ModuleHomomorphism, g::ModuleHomomorphism)
   check_composable(f, g)
   @assert f.is_left == g.is_left
   m1 = f.matrix
   local mp::Union{Nothing, Map} = nothing
   if isdefined(g, :map) 
     m1 = map_entries(g.map, m1)
     mp = g.map
   end
   if isdefined(f, :map)
     if isa(mp, Nothing)
       mp = f.map
     else
       mp = f.map*mp
     end
   end

   if f.is_left
     return ModuleHomomorphism(domain(f), codomain(g), m1*g.matrix; is_left = true, map = mp)
   else
     return ModuleHomomorphism(domain(f), codomain(g), g.matrix*m1; is_left = false)
   end
end


###############################################################################
#
#   Comparison
#
###############################################################################

# An explicit identity map matches the default. For other coefficient maps,
# only the same stored map is guaranteed to have the same action.
function _module_coefficient_map(f::ModuleHomomorphism)
  isdefined(f, :map) || return nothing
  m = f.map
  return m isa AbstractAlgebra.Map(AbstractAlgebra.IdentityMap) ? nothing : m
end

_module_coefficient_map(::ModuleIsomorphism) = nothing

function Base.:(==)(a::Union{ModuleHomomorphism, ModuleIsomorphism}, b::Union{ModuleHomomorphism, ModuleIsomorphism})
  domain(a) === domain(b) || return false
  C = codomain(a)
  C === codomain(b) || return false

  A, B = matrix(a), matrix(b)
  if A != B
    C isa FreeModule && return false
    # The stored rows represent generator images before reduction in C.
    all(i -> C(A[i:i, :]) == C(B[i:i, :]), 1:nrows(A)) || return false
  end
  _module_coefficient_map(a) === _module_coefficient_map(b) && return true

  # The zero map is independent of the action on coefficients.
  zero_images = C isa FreeModule ? iszero(A) : all(i -> iszero(C(A[i:i, :])), 1:nrows(A))
  zero_images && return true
  throw(NotImplementedError(:(==), a, b))
end

function Base.hash(a::Union{ModuleHomomorphism, ModuleIsomorphism}, h::UInt)
  C = codomain(a)
  A = matrix(a)
  h = hash(domain(a), h)
  h = hash(C, h)
  C isa FreeModule && return hash(A, h)
  for i in 1:nrows(A)
    h = hash(C(A[i:i, :]), h)
  end
  return h
end

###############################################################################
#
#   String I/O
#
###############################################################################

function show(io::IO, f::ModuleIsomorphism)
  if is_terse(io)
    print(io, "Module isomorphism")
  else
    io = pretty(io)
    io = terse(io)
    print(io, "Hom: ", Lowercase(), domain(f))
    print(io, " -> ", Lowercase(), codomain(f))
  end
end

###############################################################################
#
#   Composition
#
###############################################################################

function compose(f::ModuleIsomorphism, g::ModuleIsomorphism)
   check_composable(f, g)
   T = elem_type(base_ring(domain(f)))
   return ModuleIsomorphism{T}(domain(f), codomain(g), f.matrix*g.matrix,
                                             g.inverse_matrix*f.inverse_matrix)
end

###############################################################################
#
#   Preimage
#
###############################################################################

function AbstractAlgebra.solve_ctx(f::ModuleHomomorphism)
  # cache solver context
  if !isdefined(f, :solve_ctx)
    f.solve_ctx = AbstractAlgebra.compute_solve_ctx(f)
  end
  return f.solve_ctx::AbstractAlgebra.Solve.solve_context_type(base_ring(codomain(f)))
end

###############################################################################
#
#   Inverse
#
###############################################################################

@doc raw"""
    Base.inv(f::ModuleIsomorphism)

Return the inverse map of the given module isomorphism. This is computed
cheaply.
"""
function Base.inv(f::ModuleIsomorphism)
   T = elem_type(base_ring(domain(f)))
   return ModuleIsomorphism{T}(codomain(f), domain(f), inverse_mat(f), matrix(f))
end

function Base.inv(f::ModuleHomomorphism)
  return hom(codomain(f), domain(f), inv(matrix(f)))
end

###############################################################################
#
#   Call overload
#
###############################################################################

function (f::ModuleHomomorphism{T})(a::AbstractAlgebra.FPModuleElem{T}) where T <: NCRingElement
   parent(a) !== domain(f) && error("Incompatible module element")
   return image_fn(f)(a)
end

function (f::ModuleIsomorphism{T})(a::AbstractAlgebra.FPModuleElem{T}) where T <: RingElement
   parent(a) !== domain(f) && error("Incompatible module element")
   return image_fn(f)(a)
end

###############################################################################
#
#   Constructor validation
#
###############################################################################

function _homomorphism_image_matrix(rel::AbstractAlgebra.MatElem{T},
                                    m::AbstractAlgebra.MatElem{T};
                                    is_left::Bool = true,
                                    map::Union{Nothing, Map} = nothing) where T <: NCRingElement
   if !isa(map, Nothing)
      rel = map_entries(map, rel)
   end
   return is_left ? rel*m : m*rel
end

function _check_homomorphism(M1::AbstractAlgebra.FPModule{T},
                             M2::AbstractAlgebra.FPModule{T},
                             m::AbstractAlgebra.MatElem{T};
                             is_left::Bool = true,
                             map::Union{Nothing, Map} = nothing) where T <: NCRingElement
   for rel in rels(M1)
      iszero(M2(_homomorphism_image_matrix(rel, m; is_left, map))) ||
                                       error("Matrix does not define a homomorphism")
   end
end

function _is_identity_matrix_mod_rels(M::AbstractAlgebra.FPModule{T},
                                      A::AbstractAlgebra.MatElem{T}) where T <: RingElement
   R = base_ring(M)
   n = ngens(M)
   (nrows(A) == n && ncols(A) == n) || return false
   row = zero_matrix(R, 1, n)
   for i = 1:n
      for j = 1:n
         row[1, j] = A[i, j]
      end
      row[1, i] = row[1, i] - one(R)
      iszero(M(row)) || return false
   end
   return true
end

###############################################################################
#
#   ModuleHomomorphism constructor
#
###############################################################################

function ModuleHomomorphism(M1::AbstractAlgebra.FPModule{T},
  M2::AbstractAlgebra.FPModule{T}, m::AbstractAlgebra.MatElem{T}; is_left::Bool = true, map::Union{Nothing, Map} = nothing, check::Bool = true) where
                                                               T <: NCRingElement
   if is_left
     (nrows(m) == ngens(M1) && ncols(m) == ngens(M2)) ||
                                                      error("dimension mismatch")
   else
     (nrows(m) == ngens(M2) && ncols(m) == ngens(M1)) ||
                                                      error("dimension mismatch")
   end
   check && _check_homomorphism(M1, M2, m; is_left, map)
   return ModuleHomomorphism{T}(M1, M2, m; is_left, map)
end

function ModuleHomomorphism(M1::AbstractAlgebra.FPModule{T},
  M2::AbstractAlgebra.FPModule{T}, m::AbstractAlgebra.MatElem{T}; is_left::Bool = true, map::Union{Nothing, Map} = nothing, check::Bool = true) where
                                                               T <: RingElement
   (nrows(m) == ngens(M1) && ncols(m) == ngens(M2)) ||
                                                    error("dimension mismatch")
   @assert is_left
   check && _check_homomorphism(M1, M2, m; is_left, map)
   return ModuleHomomorphism{T}(M1, M2, m; is_left, map)
end

function ModuleHomomorphism(M1::AbstractAlgebra.FPModule{T},
                 M2::AbstractAlgebra.FPModule{T}, v::Vector{S}; check::Bool = true) where
                         {T <: RingElement, S<:AbstractAlgebra.FPModuleElem{T}}
   return ModuleHomomorphism(M1, M2, vcat([_matrix(x) for x = v]...); check)
end

function ModuleIsomorphism(M1::AbstractAlgebra.FPModule{T},
     M2::AbstractAlgebra.FPModule{T}, M::AbstractAlgebra.MatElem{T}; check::Bool = true) where
                                                               T <: RingElement
   # Put rows of m and target relations into a matrix
   R = base_ring(M1)
   R != base_ring(M2) && error("Incompatible modules")
   trels = rels(M2)
   q = length(trels)
   m = nrows(M)
   n = ncols(M)
   (ngens(M1) != m || ngens(M2) != n) &&
                                        error("Matrix of the wrong dimensions")
   check && _check_homomorphism(M1, M2, M)
   if m == 0 || n == 0
       M_inv = matrix(R, n, m, T[])
   else
      # Put matrix M and target relations in a matrix
      mat = zero_matrix(R, m + q, n)
      for i = 1:m
         for j = 1:n
            mat[i, j] = M[i, j]
         end
      end
      for i = 1:q
         for j = 1:n
            mat[m + i, j] = trels[i][1, j]
         end
      end
      # Find left inverse of mat
      N = identity_matrix(R, n)
      X = solve(mat, N)
      # Construct matrix of inverse homomorphism from first m columns of X
      M_inv = X[:, 1:m]
   end
   if check
      _check_homomorphism(M2, M1, M_inv)
      _is_identity_matrix_mod_rels(M1, M*M_inv) ||
                                   error("Matrix does not define an isomorphism")
      _is_identity_matrix_mod_rels(M2, M_inv*M) ||
                                   error("Matrix does not define an isomorphism")
   end
   return ModuleIsomorphism{T}(M1, M2, M, M_inv)
end

function hom(V::AbstractAlgebra.Module, W::AbstractAlgebra.Module, v::Vector{<:ModuleElem}; check::Bool = true)
  if ngens(V) == 0
    return ModuleHomomorphism(V, W, zero_matrix(base_ring(V), ngens(V), ngens(W)); check)
  end
  return ModuleHomomorphism(V, W, reduce(vcat, [_matrix(x) for x in v]); check)
end

function hom(V::AbstractAlgebra.Module, W::AbstractAlgebra.Module, v::MatElem; check::Bool = true, is_left::Bool = true, map::Union{Nothing, Map} = nothing)
  return ModuleHomomorphism(V, W, v; is_left, map, check)
end
