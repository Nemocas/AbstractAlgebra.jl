# very generic testing: just define ConformanceTests.generate_element(R) to produce elements of R,
# then invoke one of these functions, as appropriate:
# - test_NCRing_interface(R)
# - test_NCRing_interface_recursive(R)
# - test_Ring_interface(R)
# - test_Ring_interface_recursive(R)
# - test_Field_interface(R)
# - test_Field_interface_recursive(R)
#
# The "recursive" variants perform additional tests on algebraic
# structures derived from the original ring, by calling these helpers:
# - test_EuclideanRing_interface(R)
# - test_Poly_interface(R)
# - test_MPoly_interface(R)
# - test_MatSpace_interface(R)
# - test_MatRing_interface(R)

@nospecialize

# Return whether `f` can be evaluated on every element of `elems`.
#
# `is_unit` and `is_nilpotent` are optional parts of the (NC)Ring interface, and
# some rings implement them only for part of their elements: Oscar's
# `is_unit(::PBWAlgQuoElem)` answers for zero and for units, but throws for
# anything else. So probing a single element such as `one(R)` is not enough;
# callers pass in exactly the elements they are about to test.
function supports(f, elems)
   try
      foreach(f, elems)
   catch
      return false
   end
   return true
end

function test_NCRing_interface(R::AbstractAlgebra.NCRing; reps = 15)

   T = elem_type(R)

   @testset "NCRing interface for $(R) of type $(typeof(R))" begin

      @test T <: NCRingElem || T <: RingElement

      @testset "Functions for types and parents of rings" begin
         @test elem_type(typeof(R)) == T
         @test parent_type(T) == typeof(R)
         for i in 1:reps
            a = generate_element(R)::T
            @test parent(a) == R
         end
         @test is_domain_type(T) isa Bool
         @test is_exact_type(T) isa Bool

         # if the ring supports base_ring, verify it also supports base_ring_type and is consistent
         if applicable(base_ring, R)
           @test base_ring_type(R) == typeof(base_ring(R))
           @test base_ring_type(zero(R)) == typeof(base_ring(zero(R)))
           @test base_ring_type(typeof(R)) == typeof(base_ring(R))
           @test base_ring_type(T) == typeof(base_ring(zero(R)))
        end

         # characteristic is optional for rings (see issue #993); a ring that
         # cannot provide it cheaply must make is_known return false
         if AbstractAlgebra.is_known(characteristic, R)
            @test iszero(R(characteristic(R)))
            @test iszero(characteristic(R) * one(R))
            @test iszero(one(R) * characteristic(R))
         end
      end

      @testset "Constructors" begin
         @test R() isa T
         @test R(true) isa T
         @test R(false) isa T
         @test R(0) isa T
         @test R(1) isa T
         @test R(-2) isa T
         @test R(BigInt(0)) isa T
         @test R(BigInt(1)) isa T
         @test R(BigInt(-2)) isa T
         @test R(BigInt(3)^100) isa T
         for i in 1:reps
            a = generate_element(R)::T
            @test R(a) isa T
         end
      end

      @testset "Basic properties" begin
         @test iszero(R())       # R() is supposed to construct 0 ?
         @test iszero(zero(R))
         @test isone(one(R))
         @test iszero(R(0))
         @test isone(R(1))
         if is_trivial(R)
            @test isone(R(0))
            @test iszero(R(1))
            @test R(0) == R(1)
         end

         elems = T[generate_element(R)::T for _ in 1:reps]
         squares = T[a^2 for a in elems]
         probe = T[zero(R); one(R); elems; squares]
         has_is_unit = supports(is_unit, probe)
         has_is_nilpotent = supports(is_nilpotent, probe)

         if has_is_unit
            @test is_unit(R(1))
            if is_trivial(R)
               @test is_unit(R(0))
            else
               @test !is_unit(R(0))
               # the square of an inexact unit need not be provably a unit
               if is_exact_type(T)
                  for (a, a2) in zip(elems, squares)
                     @test is_unit(a) == is_unit(a2)
                  end
               end
            end
         end

         if has_is_nilpotent
            @test is_nilpotent(R(0))
            if is_trivial(R)
               @test is_nilpotent(R(1))
            else
               @test !is_nilpotent(R(1))
               for (a, a2) in zip(elems, squares)
                  @test is_nilpotent(a) == is_nilpotent(a2)
                  if has_is_unit
                     @test !(is_unit(a) && is_nilpotent(a))
                  end
                  if is_domain_type(T)
                     @test is_nilpotent(a) == is_zero(a)
                  end
               end
            end
         end
      end

      @testset "hash, deepcopy, equality, printing, parent" begin
         for i in 1:reps
            a = generate_element(R)::T
            @test hash(a) isa UInt
            A = deepcopy(a)
            @test !ismutable(a) || a !== A
            @test equality(a, A)
            @test hash(a) == hash(A)
            @test parent(a) === R
            @test sprint(show, "text/plain", a) isa String
         end
         @test sprint(show, "text/plain", R) isa String
      end

      @testset "mutable_copy" begin
         for i in 1:reps
            a = generate_element(R)::T
            A = deepcopy(a)
            b = mutable_copy(a)
            @test b isa T
            @test parent(b) === R
            @test equality(a, b)
            @test !ismutable(a) || a !== b

            # mutating the copy leaves the original intact
            b = add!(b, b, one(R))
            @test equality(a, A)
         end
      end

      @testset "Basic arithmetic" begin
         for i in 1:reps
            a = generate_element(R)::T
            b = generate_element(R)::T
            c = generate_element(R)::T
            A = deepcopy(a)
            B = deepcopy(b)
            C = deepcopy(c)
            @test equality(+(a), a)
            @test equality(*(a), a)
            @test equality(a^1, a)
            @test equality(a^2, a*a)
            @test equality(a^3, a*a*a)
            @test equality(a^4, a*a*a*a)
            @test equality((a + b) + c, a + (b + c))
            @test equality(a + b, b + a)
            @test equality(a - c, a + (-c))
            @test equality(a + zero(R), a)
            @test equality(a + (-a), zero(R))
            @test equality((a*b)*c, a*(b*c))
            @test equality(a*one(R), a)
            @test equality(one(R)*a, a)
            @test equality(a*(b + c), a*b + a*c)
            @test equality((a + b)*c, a*c + b*c)
            @test iszero(a*zero(R))
            @test iszero(zero(R)*a)
            @test isequal(A, a)
            @test isequal(B, b)
            @test isequal(C, c)
         end
      end

      if is_exact_type(T)
        @testset "Adhoc operations with $S" for S in adhoc_partner_rings(R)
          s0 = zero(S)
          r0 = zero(R)
          s1 = one(S)
          r1 = one(R)
          for i in 1:reps
            s2 = generate_element(S)
            r2 = R(s2)
            x = generate_element(R)

            for (s,r) in ((s0, r0), (s1, r1), (s2, r2))
              @test equality(r, s)
              @test equality(s, r)

              @test equality(x + s, x + r)
              @test equality(s + x, r + x)

              @test equality(x - s, x - r)
              @test equality(s - x, r - x)

              @test equality(x * s, x * r)
              @test equality(s * x, r * x)
            end
          end
        end
      end

      if !(R isa AbstractAlgebra.Ring)
         @testset "Basic functionality for noncommutative rings only" begin
            for i in 1:reps
               a = generate_element(R)::T
               b = generate_element(R)::T
               A = deepcopy(a)
               B = deepcopy(b)
               # documentation is not clear on divexact
               if is_domain_type(T)
                  @test iszero(b) || equality(divexact_left(b*a, b), a)
                  @test iszero(b) || equality(divexact_left(b*a, b, check = true), a)
                  @test iszero(b) || equality(divexact_left(b*a, b, check = false), a)
                  @test iszero(b) || equality(b \ (b*a), a)

                  @test iszero(b) || equality(divexact_right(a*b, b), a)
                  @test iszero(b) || equality(divexact_right(a*b, b, check = true), a)
                  @test iszero(b) || equality(divexact_right(a*b, b, check = false), a)
                  @test iszero(b) || equality((a*b) / b, a)
               else
                  try
                     t = divexact_left(b*a, b)
                     @test equality(b*t, b*a)
                     t = divexact_left(b*a, b, check = true)
                     @test equality(b*t, b*a)
                     t = divexact_left(b*a, b, check = false)
                     @test equality(b*t, b*a)
                     t = b \ (b*a)
                     @test equality(b*t, b*a)
                  catch e
                     # division may fail in many ways, but not by recursing forever
                     e isa StackOverflowError && rethrow()
                  end
                  try
                     t = divexact_right(a*b, b)
                     @test equality(t*b, a*b)
                     t = divexact_right(a*b, b, check = true)
                     @test equality(t*b, a*b)
                     t = divexact_right(a*b, b, check = false)
                     @test equality(t*b, a*b)
                     t = (a*b) / b
                     @test equality(t*b, a*b)
                  catch e
                     e isa StackOverflowError && rethrow()
                  end
               end
               @test isequal(A, a)
               @test isequal(B, b)
            end
         end
      end

      @testset "Unsafe ring operators" begin
         for i in 1:reps
            a = generate_element(R)::T
            b = generate_element(R)::T
            c = generate_element(R)::T

            test_mutating_op_like_zero(zero, zero!, a)
            test_mutating_op_like_zero(one, one!, a)

            test_mutating_op_like_neg(-, neg!, a)

            test_mutating_op_like_add(+, add!, a, b)
            test_mutating_op_like_add(-, sub!, a, b)
            test_mutating_op_like_add(*, mul!, a, b)

            test_mutating_op_like_addmul((a, b, c) -> a + b*c, addmul!, a, b, c)
            test_mutating_op_like_addmul((a, b, c) -> a - b*c, submul!, a, b, c)
         end
      end
   end

   return nothing
end


function test_Ring_interface(R::AbstractAlgebra.Ring; reps = 15)

   T = elem_type(R)

   @testset "Ring interface for $(R) of type $(typeof(R))" begin

      @test T <: RingElement

      test_NCRing_interface(R; reps = reps)

      @testset "Basic functionality for commutative rings only" begin
         # FIXME: we can't expect general rings to support inv, not even for the one
         # element, so don't test this
         #@test isone(AbstractAlgebra.inv(one(R)))
         #test_mutating_op_like_neg(AbstractAlgebra.inv, inv!, one(R))
         #test_mutating_op_like_neg(AbstractAlgebra.inv, inv!, -one(R))
         for i in 1:reps
            a = generate_element(R)::T
            b = generate_element(R)::T
            A = deepcopy(a)
            B = deepcopy(b)
            @test equality(a*b, b*a)
            # documentation is not clear on divexact
            if is_domain_type(T)
               @test iszero(b) || equality(divexact(b*a, b), a)
               @test iszero(b) || equality(divexact(b*a, b, check = true), a)
               @test iszero(b) || equality(divexact(b*a, b, check = false), a)
               if T <: RingElem
                  @test iszero(b) || equality((b*a) / b, a)
               end
               iszero(b) || test_mutating_op_like_add(divexact, divexact!, b*a, b)
            else
               try
                  t = divexact(b*a, b)
                  @test equality(t*b, a*b)
                  t = divexact(b*a, b, check = true)
                  @test equality(t*b, a*b)
                  t = divexact(b*a, b, check = false)
                  @test equality(t*b, a*b)
                  if T <: RingElem
                     t = (b*a) / b
                     @test equality(t*b, a*b)
                  end
               catch e
                  e isa StackOverflowError && rethrow()
               end
            end
            try
               (f, h) = is_zero_divisor_with_annihilator(a)
               @test parent(h) == R
               @test f == is_zero_divisor(a)
               if f
                  @test !is_zero(h)
                  @test is_zero(a*h)
               end
            catch
            end
            @test isequal(A, a)
            @test isequal(B, b)
         end
      end

      @testset "Basic properties" begin
         if is_domain_type(T)
            @test !is_irreducible(zero(R))
            @test !is_irreducible(one(R))
          end
      end

      elems = T[generate_element(R)::T for _ in 1:reps]
      # `AbstractAlgebra.sqrt` agrees with `Base.sqrt` on ring elements, but
      # only the former is exact on `BigInt` and `Rational{BigInt}`
      has_sqrt = supports([zero(R); one(R); elems]) do a
         is_square(a)
         is_square_with_sqrt(a)
         is_square(a^2)
         is_square_with_sqrt(a^2)
         AbstractAlgebra.sqrt(a^2)
         AbstractAlgebra.sqrt(a^2; check = false)
      end
      if has_sqrt
         @testset "Square roots" begin
            for a in [zero(R); one(R); elems]
               a2 = a^2
               @test is_square(a2)
               @test equality(AbstractAlgebra.sqrt(a2)^2, a2)
               @test equality(AbstractAlgebra.sqrt(a2; check = false)^2, a2)
               f, s = is_square_with_sqrt(a2)
               @test f && equality(s^2, a2)
            end
            for a in elems
               f, s = is_square_with_sqrt(a)
               @test f == is_square(a)
               if f
                  @test equality(s^2, a)
                  @test equality(AbstractAlgebra.sqrt(a)^2, a)
               else
                  @test_throws Exception AbstractAlgebra.sqrt(a)
               end
            end
         end
      end

   end

   return nothing
end

function test_Field_interface(R::AbstractAlgebra.Field; reps = 15)

   T = elem_type(R)

   @testset "Field interface for $(R) of type $(typeof(R))" begin

      test_Ring_interface(R, reps = reps)

      # unlike for rings, characteristic is required for fields
      @test AbstractAlgebra.is_known(characteristic, R)
      @test iszero(R(characteristic(R)))
      @test iszero(characteristic(R) * one(R))
      @test iszero(one(R) * characteristic(R))

      for i in 1:reps
         a = generate_element(R)::T
         A = deepcopy(a)
         if is_exact_type(T)
            @test is_unit(a) == !iszero(a)
         else
            # an inexact element may be neither provably zero nor provably a unit
            @test !(is_unit(a) && iszero(a))
         end
         if !is_zero(a)
            @test equality(a * inv(a), one(R))
            @test equality(inv(a) * a, one(R))
            test_mutating_op_like_neg(inv, inv!, a)
         end
         @test isequal(A, a)
      end
   end

   return nothing
end

function test_EuclideanRing_interface(R::AbstractAlgebra.Ring; reps = 15)

   T = elem_type(R)

   is_exact_type(T) || return

   @testset "Euclidean Ring interface for $(R) of type $(typeof(R))" begin

      for i in 1:reps
         f = generate_element(R)::T
         g = generate_element(R)::T
         m = generate_element(R)::T
         if iszero(m)
            m = one(R)
         end

         @test (AbstractAlgebra.div(f, m), mod(f, m)) == AbstractAlgebra.divrem(f, m)
         @test divides(mulmod(f, g, m) - mod(f*g, m), m)[1]

         fi = one(R)
         for i in 1:5
            fi *= f
            @test divides(fi - powermod(f, i, m), m)[1]
            @test divides(fi - mod(f^i, m), m)[1]
         end

         if is_unit(gcd(f, m))
            a = invmod(f, m)
            @test divides(mulmod(a, f, m) - one(R), m)[1]
            @test divides(powermod(f, -1, m) - a^1, m)[1]
            @test divides(powermod(f, -2, m) - a^2, m)[1]
            @test divides(powermod(f, -3, m) - a^3, m)[1]
         end

         @test divides(f*m, m) == (true, f)
         (a, b) = divides(f*m + g, m)
         @test !a || b*m == f*m + g

         @test_throws Exception remove(f, zero(R))
         @test_throws Exception valuation(f, zero(R))

         if !is_unit(m) && !iszero(f)
            n = rand(0:3)
            f *= m^n
            (v, q) = remove(f, m)
            @test valuation(f, m) == v
            @test v >= n
            @test q*m^v == f
            @test remove(q, m) == (0, q)
            @test valuation(q, m) == 0
         end

         @test !(iszero(f) && iszero(g)) || iszero(gcd(f, g))
         @test equality_up_to_units(gcd(f, g)*lcm(f, g), f*g)

         g1 = gcd(f, gcd(g, m))
         g2 = gcd(gcd(f, g), m)
         g3 = gcd(f, g, m)
         g4 = gcd([f, g, m])
         @test equality_up_to_units(g1, g2)
         @test equality_up_to_units(g2, g3)
         @test equality_up_to_units(g3, g4)

         l1 = lcm(f, lcm(g, m))
         l2 = lcm(lcm(f, g), m)
         l3 = lcm(f, g, m)
         l4 = lcm([f, g, m])
         @test equality_up_to_units(l1, l2)
         @test equality_up_to_units(l2, l3)
         @test equality_up_to_units(l3, l4)

         (d, s, t) = gcdx(f, g)
         @test d == gcd(f, g)
         @test d == s*f + t*g
         @test gcdinv(f, g) == (d, s)

         test_mutating_op_like_add(AbstractAlgebra.div, div!, f, m)
         test_mutating_op_like_add(mod, mod!, f, m)
         test_mutating_op_like_add(gcd, gcd!, f, m)
         test_mutating_op_like_add(lcm, lcm!, f, m)
         if !iszero(f*m)
           test_mutating_op_like_add(divides, divides!, f, f*m; only3arg = true)
           test_mutating_op_like_add(divides, divides!, f, m; only3arg = true)
         end
      end

   end

   return nothing
end


function test_Poly_interface(Rx::AbstractAlgebra.PolyRing; reps = 10)

   T = elem_type(Rx)

   @testset "Poly interface for $(Rx) of type $(typeof(Rx))" begin

      test_Ring_interface(Rx; reps = reps)

      x = gen(Rx)
      R = base_ring(Rx)

      @testset "Polynomial Constructors" begin
         for i in 1:reps
            a = generate_element(Rx)::T
            for b in coefficients(a)
               @assert Rx(b) isa T
            end
            @test a == Rx(collect(coefficients(a)))

            B = MPolyBuildCtx(Rx)   # TODO rename to BuildCtx
            for (c, e) in zip(AbstractAlgebra.coefficients(a), AbstractAlgebra.exponent_vectors(a))
               push_term!(B, c, e)
            end
            @test finish(B) == a
         end
         @test Rx(Int[]) == zero(Rx)
         @test Rx([0, 1, 2]) == x + 2*x^2
         @test Rx([big(0), big(1), big(2)]) == x + 2*x^2
         @test Rx(map(R, [0, 1, 2])) == x + 2*x^2
      end

      if R isa AbstractAlgebra.Field
         test_EuclideanRing_interface(Rx, reps = 2 + fld(reps, 2))
         @testset "Half-GCD" begin
            for i in 1:reps
               a = generate_element(Rx)
               b = generate_element(Rx)
               for j in 1:8
                  q = generate_element(Rx)
                  a, b = q*a + b, a
               end
               g, s, t = gcdx(a, b)
               @test g == gcd(a, b)
               @test g == s*a + t*b
               @test (g, s) == gcdinv(a, b)
               if degree(a) < degree(b)
                  a, b = b, a
               end
               degree(a) > degree(b) >= 0 || continue
               (A, B, m11, m12, m21, m22, s) = hgcd(a, b)
               @test degree(A) >= cld(degree(a), 2) > degree(B)
               @test m11*A + m12*B == a
               @test m21*A + m22*B == b
               @test m11*m22 - m21*m12 == s
               @test s^2 == 1
            end
         end
      end

      @testset "Basic functionality" begin
         @test var(Rx) isa Symbol
         @test symbols(Rx) isa Vector{Symbol}
         @test length(symbols(Rx)) == 1
         @test is_gen(gen(Rx))
         @test is_gen(x)
         @test is_monic(x)
         @test is_trivial(Rx) || !is_gen(x^2)
         for i in 1:reps
            a = generate_element(Rx)
            @test iszero(a) || degree(a) >= 0
            @test equality(a, leading_coefficient(a)*x^max(0, degree(a)) + tail(a))
            @test constant_coefficient(a) isa elem_type(R)
            @test trailing_coefficient(a) isa elem_type(R)
            @test is_monic(a) == isone(leading_coefficient(a))
         end
      end

      @testset "reverse" begin
        p = x^2 + 2*x + 3
        @test reverse(p) !== p
        @test reverse(p) == 3*x^2 + 2*x + 1
        @test reverse(p, 2) == 3*x + 2

        p = x^2 + 2*x
        reverse!(p)
        @test p == 2*x + 1

        p = x^2 + 2x
        reverse!(p, 2)
        @test p == 2
      end

      @testset "shifting" begin
        p = x^2 + 2*x + 3
        @test shift_left!(p, 1) == x^3 + 2*x^2 + 3*x
        @test shift_left!(p, 3) == x^6 + 2*x^5 + 3*x^4

        p = x^2 + 2*x + 3
        @test shift_right!(p, 1) == x + 2
        @test shift_right!(p, 2) == zero(Rx)
      end
   end

   return nothing
end


function test_MPoly_interface(Rxy::AbstractAlgebra.MPolyRing; reps = 10)

   # for simplicity, these tests for now assume exactly two generators
   @assert ngens(Rxy) == 2

   T = elem_type(Rxy)
   R = base_ring(Rxy)
   x, y = gens(Rxy)
   nonzero_element() = (g = generate_element(Rxy); is_zero(g) ? one(Rxy) : g)

   @testset "MPoly interface for $(Rxy) of type $(typeof(Rxy))" begin

      test_Ring_interface(Rxy; reps = reps)

      @testset "Basic functionality" begin
         @test symbols(Rxy) isa Vector{Symbol}
         @test length(symbols(Rxy)) == ngens(Rxy)
         @test length(gens(Rxy)) == ngens(Rxy)
         @test gens(Rxy) == [gen(Rxy, i) for i in 1:ngens(Rxy)]
         @test all(is_gen, gens(Rxy)) || is_trivial(Rxy)
         @test number_of_variables(Rxy) == ngens(Rxy)
         @test internal_ordering(Rxy) in (:lex, :deglex, :degrevlex)
      end

      @testset "Polynomial Constructors" begin
         for i in 1:reps
            a = generate_element(Rxy)::T
            for b in coefficients(a)
               @assert Rxy(b) isa T
            end

            # test MPolyBuildCtx
            B = MPolyBuildCtx(Rxy)
            for (c, e) in zip(AbstractAlgebra.coefficients(a), AbstractAlgebra.exponent_vectors(a))
               push_term!(B, c, e)
            end
            @test finish(B) == a
         end
         f = 13*x^3*y^4 + 2*x - 7
         #@test Rxy([2,-7,13], [[1,0],[0,0],[3,4]]) == f   # FIXME: interface spec does not say this is required?

         @test Rxy(R.([2,-7,13]), [[1,0],[0,0],[3,4]]) == f

         # unsorted terms, repeated exponents and zero coefficients
         B = MPolyBuildCtx(Rxy)
         push_term!(B, R(2), [0, 1])
         push_term!(B, R(3), [2, 0])
         push_term!(B, R(0), [1, 1])
         push_term!(B, R(1), [3, 3])
         push_term!(B, R(-1), [0, 1])
         push_term!(B, R(5), [0, 0])
         push_term!(B, R(-1), [3, 3])
         @test finish(B) == 3*x^2 + y + 5
         @test is_zero(finish(B))
      end

      # skip trivial rings after this, it is not worth the bother
      is_trivial(Rxy) && return

      @testset "Element properties" begin
         a = zero(Rxy)
         @test !is_monomial(a)
         @test !is_term(a)
         @test is_constant(a)
         @test !is_gen(a)
         @test !is_unit(a)
         @test is_nilpotent(a)
         @test is_homogeneous(a)
         @test length(a) == 0
         @test total_degree(a) < 0
         @test all(is_negative, degrees(a))

         a = one(Rxy)
         @test is_monomial(a)
         @test is_term(a)
         @test is_constant(a)
         @test !is_gen(a)
         @test is_unit(a)
         @test !is_nilpotent(a)
         @test is_homogeneous(a)
         @test length(a) == 1
         @test total_degree(a) == 0
         @test degrees(a) == [0, 0]

         a = x
         @test is_monomial(a)
         @test is_term(a)
         @test !is_constant(a)
         @test is_gen(a)
         @test !is_unit(a)
         @test !is_nilpotent(a)
         @test is_homogeneous(a)
         @test length(a) == 1
         @test total_degree(a) == 1
         @test degrees(a) == [1, 0]

         a = x^2
         @test is_monomial(a)
         @test is_term(a)
         @test !is_constant(a)
         @test !is_gen(a)
         @test !is_unit(a)
         @test !is_nilpotent(a)
         @test is_homogeneous(a)
         @test length(a) == 1
         @test total_degree(a) == 2
         @test degrees(a) == [2, 0]

         if !is_zero(R(2))
            a = 2*x
            @test !is_monomial(a)
            @test is_term(a)
            @test !is_constant(a)
            @test !is_gen(a)
            @test !is_unit(a)
            @test is_nilpotent(a) == is_nilpotent(R(2))
            @test length(a) == 1
            @test total_degree(a) == 1
            @test degrees(a) == [1, 0]
         end

         a = x^3 + y^4
         @test !is_monomial(a)
         @test !is_term(a)
         @test !is_constant(a)
         @test !is_gen(a)
         @test !is_unit(a)
         @test !is_nilpotent(a)
         @test !is_homogeneous(a)
         @test length(a) == 2
         @test total_degree(a) == 4
         @test degrees(a) == [3, 4]

         for i in 1:reps
            a = generate_element(Rxy)
            iszero(a) && continue
            @test length(a) >= 0
            @test sum(degrees(a)) >= total_degree(a)
         end

      end

      @testset "Term access" begin
         for i in 1:reps
            f = generate_element(Rxy)
            F = deepcopy(f)
            cs = collect(coefficients(f))
            es = collect(exponent_vectors(f))
            ms = collect(monomials(f))
            ts = collect(terms(f))
            @test length(cs) == length(es) == length(ms) == length(ts) == length(f)
            @test sum(ts; init = zero(Rxy)) == f
            for k in 1:length(f)
               @test coeff(f, k) == cs[k]
               @test coeff(f, es[k]) == cs[k]
               @test exponent_vector(f, k) == es[k]
               @test [exponent(f, k, j) for j in 1:2] == es[k]
               @test monomial(f, k) == ms[k]
               @test monomial!(zero(Rxy), f, k) == ms[k]
               @test is_monomial(ms[k])
               @test exponent_vector(ms[k], 1) == es[k]
               @test term(f, k) == ts[k]
               @test ts[k] == cs[k]*ms[k]
            end
            @test f == F

            # an exponent vector not occurring in f
            e = [total_degree(f) + 1, 0]
            @test is_zero(coeff(f, e))
            @test setcoeff!(mutable_copy(f), e, R(3)) == f + 3*x^e[1]
            if length(f) > 0
               @test setcoeff!(mutable_copy(f), es[1], R(0)) == f - ts[1]
            end
         end
      end

      @testset "Unsafe functions" begin
         for i in 1:reps
            f = generate_element(Rxy)
            cs = collect(coefficients(f))
            es = collect(exponent_vectors(f))
            n = length(f)
            # terms of `f` in reverse order, each split as `(c - 1) + 1`,
            # between two cancelling terms with an exponent not in `f`
            e = [total_degree(f) + 1, 0]
            g = zero(Rxy)
            fit!(g, 2*n + 2)
            g = set_exponent_vector!(g, 1, e)
            g = setcoeff!(g, 1, 1)
            for k in 1:n
               j = n + 1 - k
               g = set_exponent_vector!(g, 2*k, es[j])
               g = setcoeff!(g, 2*k, cs[j] - 1)
               g = set_exponent_vector!(g, 2*k + 1, es[j])
               g = setcoeff!(g, 2*k + 1, 1)
            end
            g = set_exponent_vector!(g, 2*n + 2, e)
            g = setcoeff!(g, 2*n + 2, -R(1))
            g = sort_terms!(g)
            g = combine_like_terms!(g)
            @test g == f
         end
      end

      @testset "Derivative and evaluation" begin
         @test derivative(x, 1) == 1
         @test derivative(x, 2) == 0
         @test derivative(x^3*y^2, 2) == 2*x^3*y
         for i in 1:reps
            f = generate_element(Rxy)
            g = generate_element(Rxy)
            for j in 1:2
               @test derivative(f*g, j) == derivative(f, j)*g + f*derivative(g, j)
            end

            v = rand(-10:10, 2)
            vals = R.(v)
            @test evaluate(f, vals) isa elem_type(R)
            @test evaluate(f*g, vals) == evaluate(f, vals)*evaluate(g, vals)
            @test evaluate(f + g, vals) == evaluate(f, vals) + evaluate(g, vals)
            @test evaluate(f, v) == evaluate(f, vals)
            @test f(vals...) == evaluate(f, vals)
            @test evaluate(f, [x, y]) == f
         end
      end

      if is_domain_type(R) && is_exact_type(R)
         @testset "Exact division" begin
            @test !divides(x + 1, x)[1]
            for i in 1:reps
               f = generate_element(Rxy)
               g = nonzero_element()
               @test divides(f*g, g) == (true, f)
               flag, q = divides(f, g)
               @test !flag || q*g == f
               if !is_zero(R(3))
                  @test divexact(3*f, 3) == f
                  @test divexact(R(3)*f, R(3)) == f
               end
               if !is_zero(f) && !is_unit(g)
                  v, q = remove(f*g^2, g)
                  @test v >= 2
                  @test q*g^v == f*g^2
                  @test !divides(q, g)[1]
                  @test valuation(f*g^2, g) == v
               end
            end
         end
      end

      if R isa Field
         # no term of `r` is divisible by a leading monomial in `G`
         is_reduced(r, G) = !any(all(e .>= leading_exponent_vector(g)) for e in exponent_vectors(r) for g in G)

         @testset "Division with remainder" begin
            for i in 1:reps
               f = generate_element(Rxy)
               g = nonzero_element()
               h = nonzero_element()
               @test divrem(f*g, g) == (f, zero(Rxy))
               @test div(f*g, g) == f

               q, r = divrem(f, g)
               @test f == q*g + r
               @test is_reduced(r, [g])
               @test div(f, g) == q

               qs, r = divrem(f, [g, h])
               @test f == qs[1]*g + qs[2]*h + r
               @test is_reduced(r, [g, h])
            end
         end

         # random input makes `gcd` too slow
         @testset "GCD" begin
            f = x + 1
            g = y - 2
            h = x*y + 3
            d = gcd(f*h, g*h)
            @test divides(d, h)[1] && divides(h, d)[1]
            @test is_unit(gcd(f, g))
            @test is_zero(gcd(zero(Rxy), zero(Rxy)))
            d = gcd(f*h, zero(Rxy))
            @test divides(d, f*h)[1] && divides(f*h, d)[1]
         end

         # the generic MPoly `sqrt` needs these on the coefficients
         cs = [c for i in 1:reps for c in coefficients(generate_element(Rxy))]
         has_sqrt = supports([one(R); cs]) do c
            is_square(c)
            AbstractAlgebra.sqrt(c^2; check = true)
         end

         if has_sqrt
            @testset "Square root" begin
               @test !is_square(x)
               for i in 1:reps
                  f = generate_element(Rxy)
                  @test is_square(f^2)
                  @test sqrt(f^2)^2 == f^2
                  @test sqrt(f^2; check = false)^2 == f^2
                  if !is_zero(f)
                     # odd degree in `x`
                     @test !is_square(x*f^2)
                     @test_throws Exception sqrt(x*f^2)
                  end
               end
            end
         end
      end

      # TODO: add more tests, covering everything described in the manual, see
      # https://nemocas.github.io/AbstractAlgebra.jl/dev/mpoly_interface/
      # https://nemocas.github.io/AbstractAlgebra.jl/dev/mpolynomial/
   end

   return nothing
end


function test_MatSpace_interface(S::MatSpace; reps = 10)

   ST = elem_type(S)
   R = base_ring(S)
   T = elem_type(R)

   @test base_ring_type(S) == typeof(R)
   @test parent_type(ST) == typeof(S)
   @test dense_matrix_type(R) == ST

   @testset "MatSpace interface for $(S) of type $(typeof(S))" begin

      @testset "Constructors" begin
         for k in 1:reps
            a = generate_element(S)::ST
            @test nrows(a) == nrows(S)
            @test ncols(a) == ncols(S)
            @test a == S(T[a[i, j] for i in 1:nrows(a), j in 1:ncols(a)])
            @test a == S(T[a[i, j] for i in 1:nrows(a) for j in 1:ncols(a)])
            @test a == matrix(R, T[a[i, j] for i in 1:nrows(a), j in 1:ncols(a)])
            @test a == matrix(R, nrows(S), ncols(S),
                              T[a[i, j] for i in 1:nrows(a) for j in 1:ncols(a)])

            b = similar(a)
            @test b isa ST
            @test nrows(b) == nrows(S)
            @test ncols(b) == ncols(S)

            b = similar(a, nrows(S)+1, ncols(S)+1)
            @test b isa ST
            @test nrows(b) == nrows(S)+1
            @test ncols(b) == ncols(S)+1

            b = similar(a, R)
            @test b isa MatElem
            #@test b isa ST   # undefined
            @test nrows(b) == nrows(S)
            @test ncols(b) == ncols(S)

            b = similar(a, R, nrows(S)+1, ncols(S)+1)
            @test b isa MatElem
            #@test b isa ST   # undefined
            @test nrows(b) == nrows(S)+1
            @test ncols(b) == ncols(S)+1

         end

         # zero matrices
         z = zero_matrix(R, nrows(S), ncols(S))
         @test parent(z) === S
         @test iszero(z)
         z = zero(S)
         @test parent(z) === S
         @test iszero(z)

         # (truncated) identity matrices
         if nrows(S) == ncols(S)
            e = diagonal_matrix(one(R), nrows(S), ncols(S))
            @test parent(e) === S
            @test isone(e)
            e = one(S)
            @test parent(e) === S
            @test isone(e)
         else
            e = diagonal_matrix(one(R), nrows(S), ncols(S))
            @test parent(e) === S
            @test !isone(e)
            @test_throws DomainError one(S)
         end
      end

      @testset "Views" begin
         M = matrix(R, 3, 3, BigInt[1, 2, 3, 2, 3, 4, 3, 4, 5])
         N1 = @view M[1:2, :]
         N2 = @view M[:, 1:2]
         @test N1*N2 == matrix(R, 2, 2, BigInt[14, 20, 20, 29])
      end

      @testset "mutable_copy" begin
         for k in 1:reps
            a = generate_element(S)::ST
            b = mutable_copy(a)
            @test b isa ST
            @test b == a
         end

         # entries sharing one object become distinct objects
         pos = [(i, j) for i in 1:nrows(S) for j in 1:ncols(S)]
         if length(pos) >= 2
            (i1, j1), (i2, j2) = pos[1], pos[2]
            c = generate_element(R)::T
            a = zero(S)
            a[i1, j1] = c
            a[i2, j2] = c
            b = mutable_copy(a)
            @test b == a
            @test !ismutable(c) || b[i1, j1] !== b[i2, j2]
         end
      end

      @testset "Basic manipulation of matrices" begin
         for k in 1:reps
            a = generate_element(S)::ST
            A = deepcopy(a)
            @test A isa ST

            b = zero_matrix(R, nrows(a), ncols(a))
            @test b isa ST
            for i in 1:nrows(a), j in 1:ncols(a)
               b[i, j] = a[i, j]
            end
            @test b == a

            t = transpose(a)
            @test t isa ST
            @test base_ring(t) == base_ring(a)
            @test nrows(t) == ncols(S)
            @test ncols(t) == nrows(S)
            @test transpose(t) == a
            @test a == A

            if nrows(S) == ncols(S)
              # in-place transpose! only supported for square matrices
              t = transpose!(mutable_copy(a))
              @test t isa ST
              @test base_ring(t) == base_ring(a)
              @test t == transpose(a)
            end

            z = zero_matrix(R, ncols(a), nrows(a))
            t = transpose!(z, a)
            @test t isa ST
            @test base_ring(t) == base_ring(a)
            @test t == transpose(a)
            @test a == A
         end
      end

      @testset "Row & column permutations" begin
          a = matrix(R, [1 2 ; 3 4])
          b = swap_rows(a, 1, 2)
          @test b == matrix(R, [3 4 ; 1 2])
          @test a == matrix(R, [1 2 ; 3 4])

          a = matrix(R, [1 2 ; 3 4])
          b = swap_cols(a, 1, 2)
          @test b == matrix(R, [2 1 ; 4 3])
          @test a == matrix(R, [1 2 ; 3 4])

          # TODO: reverse_rows, reverse_cols
          # TODO: add_column, add_row
          # TODO: multiply_column, multiply_row
          # TODO: ! variants (such as `swap_cols!` etc.) of all of the above
      end

      if nrows(S) == ncols(S) && R isa Ring
         @testset "Determinant" begin
            @test isone(det(one(S))) # should always hold, even for 0x0
            @test nrows(S) == 0 || iszero(det(zero(S)))

            @test isone(AbstractAlgebra.det_df(one(S))) # should always hold, even for 0x0
            @test nrows(S) == 0 || iszero(AbstractAlgebra.det_df(zero(S)))

            if base_ring_type(S) <: Field
               @test isone(AbstractAlgebra.det_fflu(one(S))) # should always hold, even for 0x0
               @test nrows(S) == 0 || iszero(AbstractAlgebra.det_fflu(zero(S)))
            end
            if base_ring_type(S) <: PolyRingElem && is_domain_type(base_ring_type(S))
               @test isone(AbstractAlgebra.det_interpolation(one(S))) # should always hold, even for 0x0
               @test nrows(S) == 0 || iszero(AbstractAlgebra.det_interpolation(zero(S)))
            end

            for k in 1:reps
               a = generate_element(S)::ST
               b = generate_element(S)::ST
               A = deepcopy(a)
               B = deepcopy(b)

               da = det(a)
               db = det(b)
               @test det(a*b) == da*db
               @test da == AbstractAlgebra.det_df(a)
               if base_ring_type(S) <: Field
                  @test da == AbstractAlgebra.det_fflu(a)
               end
               if base_ring_type(S) <: PolyRingElem && is_domain_type(base_ring_type(S))
                  @test da == AbstractAlgebra.det_interpolation(a)
               end

               @test a == A
               @test b == B
             end
         end
      end
   end

   return nothing
end

function test_MatRing_interface(S::MatRing; reps = 15)

   ST = elem_type(S)
   R = base_ring(S)
   T = elem_type(R)

   @test nrows(S) == ncols(S)

   @testset "MatRing interface for $(S) of type $(typeof(S))" begin

      test_NCRing_interface(S, reps = reps)

      @testset "Constructors" begin
         for k in 1:reps
            a = generate_element(S)::ST
            @test nrows(a) == nrows(S)
            @test ncols(a) == ncols(S)
            @test a == S(T[a[i, j] for i in 1:nrows(a), j in 1:ncols(a)])
            @test a == S(T[a[i, j] for i in 1:nrows(a) for j in 1:ncols(a)])
         end
         @test iszero(zero(S))
         @test isone(one(S))
         if is_trivial(S)
            @test iszero(one(S))
            @test isone(zero(S))
         else
            @test !iszero(one(S))
            @test !isone(zero(S))
         end
      end

      @testset "Basic manipulation of matrices" begin
         for k in 1:reps
            a = generate_element(S)::ST
            A = deepcopy(a)
            b = zero(S)
            for i in 1:nrows(a), j in 1:ncols(a)
               b[i, j] = a[i, j]
            end
            @test b == a
            @test transpose(transpose(a)) == a
            @test a == A
         end
      end

      if R isa Ring
         @testset "Determinant" begin
            @test isone(det(one(S))) # should always hold, even for 0x0
            @test degree(S) == 0 || iszero(det(zero(S)))

            for k in 1:reps
               a = generate_element(S)::ST
               b = generate_element(S)::ST
               A = deepcopy(a)
               B = deepcopy(b)
               @test det(a*b) == det(a)*det(b)
               @test a == A
               @test b == B
            end
         end
      end
   end

   return nothing
end

function test_NCRing_interface_recursive(R::AbstractAlgebra.NCRing; reps = 15)
   test_NCRing_interface(R; reps = reps)
   for d in 0:3
     S = matrix_ring(R, d)
     test_MatRing_interface(S, reps = 2 + fld(reps, 8))
   end
   for (r,c) in ( (0,0), (1,0), (0,2), (2,2), (2,3), (3,2) )
     S = matrix_space(R, r,c)
     test_MatSpace_interface(S, reps = 2 + fld(reps, 10))
   end
end

function test_Ring_interface_recursive(R::AbstractAlgebra.Ring; reps = 15)
   test_Ring_interface(R; reps = reps)
   test_NCRing_interface_recursive(R; reps = reps)

   Rx, _ = polynomial_ring(R, :x)
   test_Poly_interface(Rx, reps = 2 + fld(reps, 2))

   Rxy, _ = polynomial_ring(R, [:x, :y])
   @testset "MPoly ring constructor over $(R)" begin
      @test polynomial_ring(R, [:x, :y])[1] === Rxy
      @test polynomial_ring(R, [:x, :y]; cached = false)[1] !== Rxy
      @test polynomial_ring(R, [:x, :y]; internal_ordering = :deglex)[1] !== Rxy
      @test mpoly_ring_type(R) == typeof(Rxy)
      @test mpoly_type(R) == elem_type(Rxy)
      @test mpoly_type(elem_type(R)) == elem_type(Rxy)
   end
   test_MPoly_interface(Rxy, reps = 2 + fld(reps, 2))
end

function test_Field_interface_recursive(R::AbstractAlgebra.Field; reps = 15)
   test_Ring_interface_recursive(R, reps = reps)
   test_Field_interface(R, reps = reps)
end

@specialize
