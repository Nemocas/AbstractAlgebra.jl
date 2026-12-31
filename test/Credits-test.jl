module CreditsTest
  # Import under a different name: the macros must not need `AbstractAlgebra` by name.
  import AbstractAlgebra as AA

  const SOFTA = AA.Credit("softA", "10.5281/zenodo.0000001")
  const PAPERB = AA.Credit("paperB", "10.1000/paperB")
  a(x) = (AA.@credit SOFTA; 2x)
  b(x) = (AA.@credit PAPERB; a(x) + 1)
end

# Test that @collect_credits records the hits of @credit, and nothing otherwise.
@testset "Credits" begin
  using .CreditsTest: SOFTA, PAPERB, a, b
  COLLECTIONS = AbstractAlgebra.Credits.COLLECTIONS

  @test b(1) == 3
  @test COLLECTIONS[] === nothing

  cred = @collect_credits (b(1), a(1))
  @test cred.mode === :first
  @test keys(cred) == Set([SOFTA, PAPERB])
  @test only(values(cred[SOFTA])) == 1
  site = String(only(keys(cred[SOFTA])))
  @test occursin("CreditsTest at Credits-test.jl:", site)
  @test isempty(cred.traces)

  cred = @collect_credits mode = :count (b(1), a(1))
  @test only(values(cred[SOFTA])) == 2
  @test only(values(cred[PAPERB])) == 1

  cred = @collect_credits mode = :trace (b(1), a(1))
  @test only(values(cred[SOFTA])) == 1
  @test length(cred.traces) == 2
  @test all(tr -> tr[1].func in (:a, :b), values(cred.traces))
  @test occursin("softA (doi:10.5281/zenodo.0000001)", sprint(show, MIME"text/plain"(), cred))

  @test_throws ArgumentError @collect_credits mode = :all a(1)
  @test isempty(@collect_credits 1 + 1)
  @test Credit("x", "") != Credit("x", "")

  cred = @collect_credits r = b(2)
  @test r == 5
  @test keys(cred) == Set([SOFTA, PAPERB])

  function g()
    cred = @collect_credits r = a(3)
    return r, length(keys(cred))
  end
  @test g() == (6, 1)

  local inner
  outer = @collect_credits mode = :count begin
    a(1)
    inner = @collect_credits b(1)
  end
  @test keys(inner) == Set([SOFTA, PAPERB])
  @test only(values(inner[SOFTA])) == 1
  @test only(values(outer[SOFTA])) == 2

  cred = @collect_credits mode = :count fetch.([Threads.@spawn a(i) for i in 1:1000])
  @test only(values(cred[SOFTA])) == 1000

  local tasks
  go = Threads.Event()
  cred = @collect_credits tasks = [Threads.@spawn (wait(go); a(1)) for _ in 1:4]
  notify(go)
  foreach(wait, tasks)
  @test isempty(cred)

  # the shortcut for repeated hits must not hide hits from other collections
  ch1, ch2 = Channel(1), Channel(1)
  tx = Threads.@spawn @collect_credits (a(1); put!(ch1, 1); take!(ch2); a(1))
  take!(ch1)
  credy = @collect_credits a(1)
  put!(ch2, 1)
  @test !isempty(credy) && !isempty(fetch(tx))

  local t
  go2 = Threads.Event()
  @collect_credits t = Threads.@spawn (wait(go2); a(1))
  credy = @collect_credits (notify(go2); wait(t); a(1))
  @test !isempty(credy)

  file = tempname()
  write(file, """
    @Article{Ab12,
      author    = {Kemper, Gregor and W. Riha and {The Sage Developers}},
      title     = {{A {B}}
                   C},
      booktitle = {D},
      doi       = {10.1000/ab}
    }
    @Misc{C-D.3*1, doi = "10.1000/cd"}
    @Misc{Ef, title = "E F", doi = {10.1000/ef}}
    @Book{NoDoi, title = {E}}
    """)
  creds = read_credits(file)
  @test keys(creds) == Set([:Ab12, Symbol("C-D.3*1"), :Ef])
  @test creds[:Ab12].name == "Kemper, Riha, The Sage Developers: A B C"
  @test creds[:Ab12].doi == "10.1000/ab"
  @test creds[Symbol("C-D.3*1")].name == "C-D.3*1"
  @test creds[Symbol("C-D.3*1")].doi == "10.1000/cd"
  @test creds[:Ef].name == "E F"

  h() = @credit creds[:NoDoi]
  @test h() === nothing
  @test_throws KeyError @collect_credits h()

  @test_throws ErrorException @collect_credits (a(1); error("boom"))
  outer = @collect_credits try
    @collect_credits (a(1); error("boom"))
  catch
  end
  @test only(values(outer[SOFTA])) == 1
  h2() = @collect_credits (a(1); return 7)
  outer = @collect_credits r = h2()
  @test r == 7
  @test only(values(outer[SOFTA])) == 1
  @test COLLECTIONS[] === nothing
  @test AbstractAlgebra.Credits.ACTIVE[] == 0
end

# Test hits inside `with_logger`. JULIA_1_10: on Julia 1.10, the ScopedValues.jl
# backport keeps the scope in the current logger, and `with_logger` hides it.
@testset "Credits and loggers (Julia $VERSION)" begin
  using .CreditsTest: SOFTA, a
  using Base.CoreLogging: current_logger, with_logger, NullLogger
  outside = current_logger()
  cred = @collect_credits mode = :count begin
    inside = current_logger()
    with_logger(() -> a(1), NullLogger())
    @test_logs (:info, "hi") (@info "hi"; a(1))   # @test_logs uses with_logger
  end
  if VERSION < v"1.11"   # JULIA_1_10: remove this branch, keep the else branch
    @test inside !== outside
    @test isempty(cred)
    ScopedValues = parentmodule(AbstractAlgebra.Credits.ScopedValue)
    cred = @collect_credits ScopedValues.with_logger(() -> a(1), NullLogger())
    @test only(values(cred[SOFTA])) == 1
  else
    @test inside === outside
    @test only(values(cred[SOFTA])) == 2
  end
end
