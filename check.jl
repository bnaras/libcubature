# The nine problems, seen from Cubature.jl. Usage: julia check.jl      (needs only Cubature.jl)
import Cubature
using Cubature: hquadrature, pquadrature, hcubature, pcubature

const n = Ref(0)
counted(f) = (args...) -> (n[] += 1; f(args...))

function show_result(what, call, exact)
    n[] = 0
    result = try
        value, err = call()
        "$value, error $err"
    catch e
        "EXCEPTION: " * first(sprint(showerror, e), 60)
    end
    println(what, "\n    ", result, "   (", n[], " evaluations)\n    exact: ", exact)
end

# Runs code in a process of its own, because it can crash
function show_process(what, code)
    command = `$(Base.julia_cmd()) --project=$(Base.active_project()) -e $("import Cubature; " * code)`
    p = run(pipeline(ignorestatus(command); stdout = devnull, stderr = devnull))
    println(what, "\n    ", p.termsignal != 0 ? "Julia CRASHED with signal $(p.termsignal)" :
                            p.exitcode != 0 ? "Julia ended with exit code $(p.exitcode)" : "an exception, and Julia goes on")
end

# Number 9 also runs in a process of its own, so that Julia's memory for the other parts does not count
function stop_many(times)
    for _ in 1:times
        n[] = 0
        try
            hcubature(x -> (n[] += 1) > 1000 ? error("stop") : sqrt(abs(x[1] - 0.3)) * x[2] * x[3], zeros(3), ones(3))
        catch
        end
    end
end
function memory_after(times)
    stop_many(times)
    GC.gc()
    Sys.maxrss() / 2^20
end
if ARGS == ["memory"]
    memory = [memory_after(1000); [memory_after(50_000) for _ in 1:3]]
    println("MB more memory in use after each of three rounds of 50000 times: ", join(round.(Int, diff(memory)), ", "))
    exit()
end

println("1. The weights of the rules with 65537 or more points")
for sd in (1e-3, 1e-4, 5e-5, 2e-5, 1e-5)
    show_result("normal density with standard deviation $sd: pquadrature(x -> exp(-(x/$sd)^2/2) / ($sd*sqrt(2pi)), -1, 1)",
                () -> pquadrature(counted(x -> exp(-(x / sd)^2 / 2) / (sd * sqrt(2pi))), -1, 1), 1)
end
show_result("pquadrature(x -> 1 + cos(100_000x), -1, 1)", () -> pquadrature(counted(x -> 1 + cos(100_000x)), -1, 1), 2 + 2sin(1e5) / 1e5)
show_result("pquadrature(x -> x^0.1, 0, 1, reltol = 1e-10)", () -> pquadrature(counted(x -> x^0.1), 0, 1; reltol = 1e-10), 1 / 1.1)

println("\n2. NaN is returned as a success. sin(x)/x is NaN at 0, the center of the interval")
si = 1.892166140734366
show_result("hquadrature(x -> sin(x)/x, -1, 1)", () -> hquadrature(counted(x -> sin(x) / x), -1, 1), si)
show_result("pquadrature(x -> sin(x)/x, -1, 1)", () -> pquadrature(counted(x -> sin(x) / x), -1, 1), si)

println("\n3. The lower limit is above the upper limit")
g(x) = sqrt(abs(x - 0.3))
exact = (0.3^1.5 + 0.7^1.5) / 1.5
show_result("hquadrature(x -> sqrt(abs(x - 0.3)), 0, 1, reltol = 1e-6)", () -> hquadrature(counted(g), 0, 1; reltol = 1e-6), exact)
show_result("hquadrature(x -> sqrt(abs(x - 0.3)), 1, 0, reltol = 1e-6)", () -> hquadrature(counted(g), 1, 0; reltol = 1e-6), -exact)

println("\n4. PAIRED, for the complex integrand s (exp(-x) + i sqrt(x)), with maxevals = 10^6")
for s in (1, -1)
    f(x, v) = (v[1] = s * exp(-x); v[2] = s * sqrt(x))
    show_result("s = $s", () -> hquadrature(2, counted(f), 0, 1; reltol = 1e-6, maxevals = 10^6, error_norm = Cubature.PAIRED),
                [s * (1 - exp(-1)), s * 2 / 3])
end

println("\n5. 0.5 (1+x)^(-1.5) on (0, Inf)")
h(x) = 0.5 * (1 + x)^(-1.5)
show_result("x = t/(1-t), as in the README of the C library", () -> hquadrature(counted(t -> h(t / (1 - t)) / (1 - t)^2), 0, 1), 1.0)
show_result("x = (1-t)/t", () -> hquadrature(counted(t -> h((1 - t) / t) / t^2), 0, 1), 1.0)

println("\n6. pcubature evaluates beyond the limits")
show_result("pquadrature(x -> sqrt(1.2 - x), 1, 1.2, reltol = 1e-3)", () -> pquadrature(counted(x -> sqrt(1.2 - x)), 1, 1.2; reltol = 1e-3),
            0.2^1.5 / 1.5)

println("\n7. Many dimensions")
catching(code) = "try; $code; catch; end"
show_process("pcubature in 64 dimensions", catching("Cubature.pcubature(x -> 1.0, zeros(64), ones(64); maxevals = 100)"))
show_process("hcubature in 20 dimensions with 2027 integrands",
             catching("Cubature.hcubature(2027, (x, v) -> (v .= 1), zeros(20), ones(20); maxevals = 100)"))

println("\n8. maxevals = 100 in 6 dimensions, where the first grid has 729 points")
show_result("pcubature", () -> pcubature(counted(x -> exp(-sum(abs2, x))), zeros(6), ones(6); maxevals = 100), 0.7468241328124271^6)

println("\n9. An exception in the integrand, after 1000 evaluations in 3 dimensions")
print(read(`$(Base.julia_cmd()) --project=$(Base.active_project()) $(@__FILE__) memory`, String))

println("\nThe two questions")
show_result("maxevals = 45 is reached: hquadrature(x -> 1 + cos(300x), 0, 1)", () -> hquadrature(counted(x -> 1 + cos(300x)), 0, 1; maxevals = 45),
            1 + sin(300) / 300)
show_result("issue 53: pquadrature(x -> exp(-cos(4pi * x)), 0, 1)", () -> pquadrature(counted(x -> exp(-cos(4pi * x))), 0, 1), 1.2660658777520084)
