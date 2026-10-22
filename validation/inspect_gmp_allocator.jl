# Read active GMP hooks; do not modify the host's allocation functions.
using Libdl
library = Libdl.dlopen(Base.GMP.libgmp)
allocate, reallocate, release = Ref{Ptr{Cvoid}}(), Ref{Ptr{Cvoid}}(), Ref{Ptr{Cvoid}}()
ccall(
    Libdl.dlsym(library, :__gmp_get_memory_functions),
    Cvoid,
    (Ref{Ptr{Cvoid}}, Ref{Ptr{Cvoid}}, Ref{Ptr{Cvoid}}),
    allocate,
    reallocate,
    release,
)
output = joinpath(@__DIR__, "..", "output", "lateral_repair", "julia_gmp_allocator.txt")
mkpath(dirname(output))
open(output, "w") do io
    println(io, "library=", Libdl.dlpath(library))
    println(
        io,
        "allocate_is_julia_gc_counted_malloc=",
        allocate[] == cglobal(:jl_gc_counted_malloc),
    )
    println(
        io,
        "reallocate_is_julia_gc_counted_realloc=",
        reallocate[] == cglobal(:jl_gc_counted_realloc_with_old_size),
    )
    println(
        io,
        "free_is_julia_gc_counted_free=",
        release[] == cglobal(:jl_gc_counted_free_with_size),
    )
end
print(read(output, String))
