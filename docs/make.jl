using Documenter, AbstractAlgebra

DocMeta.setdocmeta!(AbstractAlgebra, :DocTestSetup, AbstractAlgebra.doctestsetup(); recursive = true)
DocMeta.setdocmeta!(AbstractAlgebra, :DocTestTeardown, AbstractAlgebra.doctestteardown(); recursive = true)

const render_pdf = "--pdf" in ARGS
const run_doctests = !("--nodoctests" in ARGS)

makedocs(
        format = render_pdf ? Documenter.LaTeX() : Documenter.HTML(;
                size_threshold_warn = 204800,
                size_threshold = 409600,
            ),
         sitename = "AbstractAlgebra.jl",
         modules = [AbstractAlgebra],
         clean = true,
         doctest = run_doctests,
         meta = AbstractAlgebra.docmeta(),
         checkdocs = :none,
         pages    = [
             "index.md",
             "Fundamental interface of AbstractAlgebra.jl" => [
                 "types.md",
                 "visualizing_types.md",
             ],
             "constructors.md",
             "Rings" => [
                 "ring_introduction.md",
                 "ring.md",
                 "integer.md",
                 "total_fraction.md",
                 "polynomial.md",
                 "mpolynomial.md",
                 "universal_ring.md",
                 "laurent_polynomial.md",
                 "laurent_mpolynomial.md",
                 "puiseux_mpolynomial.md",
                 "series.md",
                 "puiseux.md",
                 "mseries.md",
                 "residue.md",
             ],
             "Non-commutative rings" => [
                 "ncring_introduction.md",
                 "ncpolynomial.md",
                 "free_associative_algebra.md",
                 "matrix_algebras.md",
             ],
             "Fields" => [
                 "field_introduction.md",
                 "field.md",
                 "fraction.md",
                 "rational.md",
                 "function_field.md",
                 "finfield.md",
                 "real.md",
             ],
             "Groups" => [
                 "perm.md",
                 "ytabs.md",
             ],
             "Modules" => [
                 "module_introduction.md",
                 "module.md",
                 "free_module.md",
                 "submodule.md",
                 "quotient_module.md",
                 "direct_sum.md",
                 "module_homomorphism.md",
             ],
             "Ideals" => [
                 "ideal.md",
             ],
             "Matrices" => [
                 "matrix_introduction.md",
                 "Working with matrices" => [
                    "matrix_construction.md",
                    "matrix_manipulation.md",
                    "matrix_predicates.md",
                    "matrix_properties.md",
                    "matrix_normal_forms.md",
                    "how_to_linear_solve.md",
                 ],
                 "matrix_spaces.md",
                 "Developer documentation" => [
                    "matrix_implementation.md"
                 ],
             ],
             "Maps" => [
                 "map_introduction.md",
                 "functional_map.md",
                 "map_cache.md",
                 "map_with_inverse.md",
             ],
             "Miscellaneous" => [
                 "misc.md",
                 "assertions.md"
             ],
             "Interfaces" => [
                 "interface_introduction.md",
                 "ring_interface.md",
                 "euclidean_interface.md",
                 "poly_interface.md",
                 "mpoly_interface.md",
                 "series_interface.md",
                 "residue_interface.md",
                 "field_interface.md",
                 "fraction_interface.md",
                 "module_interface.md",
                 "ideal_interface.md",
                 "matrix_interface.md",
                 "map_interface.md",
                 "rand.md",
                 "linear_solving.md",
             ],
         ]
)

should_push_preview = true
if get(ENV, "GITHUB_ACTOR", "") == "dependabot[bot]"
   # skip preview for dependabot PRs as they fail due to lack of permissions
   should_push_preview = false
end

# the PDF is not deployed, CI uploads it as an artifact
render_pdf || deploydocs(
   repo   = "github.com/Nemocas/AbstractAlgebra.jl.git",
   target = "build",
   push_preview = should_push_preview,
)
