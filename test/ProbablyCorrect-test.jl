using Test

@testset "ProbablyCorrect foundations" begin
  add_probably_correct_family(:JustForTesting)
  set_probably_correct_mode(true)
  set_probably_correct_mode(:JustForTesting, false)
  @test !get_probably_correct_mode(:JustForTesting)
  set_probably_correct_mode(false)
  @test !get_probably_correct_mode(:JustForTesting)
  function test_func(n::Int)
    (n >= 0) && return n
    get_probably_correct_mode(:JustForTesting) && @record_probably_correct_step(:test_func, (n,), -n)
    return -n
  end
  @test is_empty(probably_correct_steps_get())
  test_func(1);
  @test is_empty(probably_correct_steps_get())
  test_func(-1);
  @test is_empty(probably_correct_steps_get())
  
  set_probably_correct_mode(:JustForTesting)
  @test get_active_probably_correct_families() == [:JustForTesting]
  test_func(1);
  @test is_empty(probably_correct_steps_get())
  test_func(-1);
  @test length(probably_correct_steps_get()) == 1

  probably_correct_steps_clear()
  @test is_empty(probably_correct_steps_get())

  set_probably_correct_mode(:JustForTesting, false)
  @test is_empty(probably_correct_steps_get())
  test_func(1);
  @test is_empty(probably_correct_steps_get())
  test_func(-1);
  @test is_empty(probably_correct_steps_get())
  
  set_probably_correct_mode()
  test_func(1);
  @test is_empty(probably_correct_steps_get())
  test_func(-1);
  @test length(probably_correct_steps_get()) == 1

  probably_correct_steps_clear()
  set_probably_correct_mode(false)
end
