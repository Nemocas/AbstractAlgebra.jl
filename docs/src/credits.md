```@meta
CurrentModule = AbstractAlgebra
CollapsedDocStrings = true
DocTestSetup = AbstractAlgebra.doctestsetup()
```

# Credits

Credits record which software and papers a computation uses, so that one knows
what to cite. A developer marks the code that implements an algorithm with
`@credit`. A user evaluates a computation with `@collect_credits` and gets the
credits it hits. Without `@collect_credits`, `@credit` does nothing and costs a
few nanoseconds.

## Adding credits

Define each credit once, as a `const`, with a name for printing, for example
"Authors: Title", and a DOI. Mark the function that implements the algorithm
with `@credit`:

```jldoctest credits
julia> module MyPackage
         using AbstractAlgebra
         const CREDIT_Foo23 = Credit("Foo, Bar: An algorithm", "10.1000/foo23")
         foo(n) = (@credit CREDIT_Foo23; n + 1)
         bar(n) = sum(foo(i) for i in 1:n)
       end;
```

Put `@credit` at the start of the function, not into an inner loop: the user
wants to know which algorithms ran, not how often a loop ran.

A package with a BibTeX file can read all of its entries that have a DOI with
`read_credits`, and use the keys of the file. The name of each credit comes from
the authors and the title:

```jldoctest credits
julia> file = tempname();

julia> write(file, """
       @Article{Foo23,
         author = {Foo, Ann and Bar, Bob},
         title  = {An algorithm},
         doi    = {10.1000/foo23}
       }
       """);

julia> const CREDITS = read_credits(file)
Dict{Symbol, Credit} with 1 entry:
  :Foo23 => Credit("Foo, Bar: An algorithm", "10.1000/foo23")

julia> baz(n) = (@credit CREDITS[:Foo23]; 2n);
```

`@credit CREDITS[:Foo23]` looks up the key only while a `@collect_credits`
runs. A wrong key throws a `KeyError` then, not when the package is loaded.

## Collecting credits

`@collect_credits` evaluates an expression and returns the credits it hits.
Assignments in the expression stay visible:

```jldoctest credits
julia> cred = @collect_credits r = MyPackage.bar(10);

julia> r
65

julia> [(c.name, c.doi) for c in keys(cred)]
1-element Vector{Tuple{String, String}}:
 ("Foo, Bar: An algorithm", "10.1000/foo23")
```

For each credit, `cred[c]` maps the locations of its `@credit` to their hits.
With `mode = :count` it counts the hits, with `mode = :trace` it also records
the stack trace of the first hit at each location:

```jldoctest credits
julia> cred = @collect_credits mode = :count MyPackage.bar(10);

julia> c = only(keys(cred));

julia> only(values(cred[c]))
10
```

Hits in tasks started in the expression are recorded as long as the
`@collect_credits` runs.

```@docs
Credit
@credit
read_credits
@collect_credits
```
