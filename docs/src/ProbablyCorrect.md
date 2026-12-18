```@meta
CurrentModule = AbstractAlgebra
CollapsedDocStrings = true
DocTestSetup = AbstractAlgebra.doctestsetup()
```

# Prototype _Probably Correct Mode_

**This foundation is still EXPERIMENTAL: future UI/API changes may occur!**

This prototype is **not threadsafe.**

We welcome constructive feedback about design improvements supported by
genuine use cases.  For the moment we adopt a KISS design principle.



# Probably correct computations

`AbstractAlgebra.jl` provides the foundations upon which _fast and probably correct_
implementations can be built (in a coherent manner).  The reason behind this
is that there are some operations where we can compute a _probably correct_
result much faster than a guaranteed correct result: a classical example is
primality testing, where the iterated Miller-Rabin method gives an almost
surely correct result must faster than the currently best-known, guaranteed
algorithms.

This documentation comprises three parts: guidance for users, for developers, and for maintainers.


## USER DOC: _How to tell Oscar to use probably correct mode_

**EXPERIMENTAL FEATURE**

Unless you say otherwise, all user-facing OSCAR functions will use
guaranteed-correct algorithms.  Some OSCAR functions offer a probably
correct variant, which computes the same result with high probability while
taking less time.  The documentation for the function states whether it has
a probably correct variant.

Reiterating: _probably correct mode_ permits some computations to be faster
at the cost of potentially producing an incorrect result (though with low
probability).  By default _probably correct mode_ is disabled -- it must be
explicitly enabled.  _Probably correct mode_ can be enabled either globally
or individually for each applicable function family.  Here is a typical
workflow:
```
set_probably_correct_mode(true);   # enable probably correct mode globally
probably_correct_steps_clear();
### RUN YOUR COMPUTATION ###
probably_correct_steps_get()  # list of only probably correct steps
set_probably_correct_mode(false);  # disable probably correct mode globally
```

### Enabling/Disabling probably correct mode

`set_probably_correct_mode` is the function for enabling or disabling
_probably correct mode;_ it can do this globally or for a specific function
family.

For instance, we can enable _probably correct mode_ for the `:is_prime`
family by running:
```
    set_probably_correct_mode(:is_prime, true);
```
And to disable it for the same function family, we do
```
    set_probably_correct_mode(:is_prime, false);
```

If the function family is not specified then _probably correct mode_ is
enabled/disabled globally, _i.e._ all registered function families will be
enabled/disabled.


### Log of only probably correct steps

A log of _only probably correct steps_ is kept.  Each entry in the log indicates
where a potentially incorrect result was produced: the entry records which
function was called, the arguments there were passed, and the returned value.
If the log is empty then no steps were _only probably correct,_ so the final
result of your computation is guaranteed correct (as much as can be).

There are two functions associated to this log:
```
probably_correct_steps_clear()
probably_correct_steps_get()
```
The first deletes all entries in the log; the second returns the log as a Julia
`Vector{ProbablyCorrectStepInfo}`.  Each `ProbablyCorrectStepInfo` data-structure
records the name of the function called, the values of the supplied arguments,
and the returned value.

**The design of this data-structure is likely to be revised!**


#### Interpreting and using the log

If the log is non-empty then one could, in principle, verify by some independent
means each _only probably correct_ result -- this would then certify that the
final result is indeed correct.

Some functions with a _probably correct_ variant make log entries in an
"intelligent" manner.  For instance, in OSCAR the function `is_prime` always
gives a guaranteed result for small enough arguments.  So if _probably correct mode_
is enabled for the `:is_prime` family, and `is_prime` is called with a small
argument then no log entry is recorded since the result is surely correct.  Indeed,
for the function `is_prime`, regardless of argument size, if return value is `false`
then the result is surely correct; so no log entry will be made.


###  Example of use

**This example requires use of OSCAR** since the code here in `AbstractAlgebra`
lays only the foundations.  We shall use the function `is_prime` to illustrate
behaviour of _probably correct mode._
```
# First we disable probably correct mode globally:
set_probably_correct_mode(false)

# Clear any pre-existing log entries:
probably_correct_steps_clear()

probably_correct_steps_get()  # should be an empty list

# Set-up the values we shall use
p1 = 97;                    # "small" prime
p2 = 73742412689492826067;  # prime, below FLINT 80-bit bound
N = p1^20;                  # bigger than FLINT 80-bit bound, clearly not prime
p3 = next_prime(N);         # prime above FLINT 80-bit bound

# Call is_prime several times:
is_prime(p1)  # true
is_prime(p2)  # true
is_prime(N)   # false
is_prime(p3)  # true

# Since probably correct mode was disabled the log is empty
isempty(probably_correct_steps_get())  ||  println("OOPS!");

# Now repeat the above calls but with probably correct mode enabled for the
# family `:is_prime` (includes both `is_prime` and `next_prime` functions)
set_probably_correct_mode(:is_prime)

is_prime(p1)  # true
isempty(probably_correct_steps_get())  ||  println("OOPS!");

is_prime(p2)  # true
isempty(probably_correct_steps_get())  ||  println("OOPS!");

is_prime(N)   # false
isempty(probably_correct_steps_get())  ||  println("OOPS!");

is_prime(p3)  # true
(length(probably_correct_steps_get()) == 1)  ||  println("OOPS!");

next_prime(p3);
(length(probably_correct_steps_get()) == 2)  || println("OOPS!");

# Now we look at the only probably correct steps recorded in the log.
# We expect one entry from the call `is_prime(p3)` and another one from
the call to `next_prime(p3)`:
probably_correct_steps_get()
```



## DEVELOPER DOC: _How to modify a function to exploit probably correct mode_

**EXPERIMENTAL FEATURE**

We shall need the following function and macro:
```
   get_probably_correct_mode(family::Symbol)
   @record_probably_correct_step(fn_name, argv, result)
```
The first returns `true` iff _probably correct mode_ for the specified family is enabled.
The second records an only probably correct step, where
*   `fn_name::Symbol`   indicates the name of function which invoked the macro
*   `argv::Tuple`       contains the argument values supplied
*   `result::Any`       is the result produced

It is worthwhile looking at a concrete example: a simple example can be
found in the implementation of `is_prime(::ZZRingElem)` in the file
`Nemo/src/flint/fmpz.jl`.  **THIS CODE WILL BECOME AVAILABLE SOON!**
For convenience, we include a copy of the code in the example below.

There are three steps to complete:
0. Decide a `Symbol` name for the new family of function with probably correct variants.
1. Register the family by calling `add_probably_correct_family` in the initialization code for the package.
2. Inside the function(s) you are modifying, insert a check whether _probably correct mode_ is enabled for the family, and if so, call the macro `record_probably_correct_step`.


### Example

Here is a copy of the updated `is_prime` function as illustrative example:
```
   function is_prime(x::ZZRingElem)
     !is_probable_prime(x) && return false
     (x <= (Int128(1) << 80)) && return true  # guaranteed correct by FLINT doc
     if get_probably_correct_mode(:is_prime)
       @record_probably_correct_step(:is_prime, (x,), true);
       return true
     end
     return Bool(@ccall libflint.fmpz_is_prime(x::Ref{ZZRingElem})::Cint)
   end
```

The function `is_probable_prime` is fast and probably correct.  Now, if
`is_probable_prime(x)` returns `false` then we know the result is correct,
so can return immediately (without recording the call in the log of only
probably correct steps).  The FLINT documentation for `is_probable_prime`
states that the result is guaranteed correct  when `x <= Int128(1)<<80`;
we check that condition and if it holds, we return the guaranteed result.
Finally, we handle the case where `is_probable_prime` could rarely return
a wrong result.  If _probably correct mode_ for the family `is_prime` is
enabled, we record the _only probably correct step,_ and then return `true`
(which is very probably correct).  If _probably correct mode_ is not
enabled, we call FLINT's potentially costly `fmpz_is_prime` function to
provide a guaranteed result.

Here is a simplistic but _less desirable_ variant of `is_prime`:
```
   function is_prime(x::ZZRingElem)
     @record_probably_correct_step(:is_prime, (x,));
     !is_probable_prime(x) && return false
     return Bool(@ccall libflint.fmpz_is_prime(x::Ref{ZZRingElem})::Cint)
   end
```
The disadvantage with this simplistic approach is that we record only
probably correct steps even when we know (from the FLINT documentation)
that the result is guaranteed correct.  This is undesirable because it
could fill the log with "false alarms".


## MAINTAINER DOC

The maintainer doc is in the source file: namely, `src/ProbablyCorrect.jl`
