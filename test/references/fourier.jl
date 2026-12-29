# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# A radix-two reference transform shared by binary and arbitrary precision.
# Its normalization gives Fourier coefficients after division by the grid size.
struct FourierGrid{T}
    reversal::Vector{Int}
    roots::Vector{Complex{T}}
end

function FourierGrid(::Type{T}, n::Int) where T
    n >= 4 && ispow2(n) || throw(ArgumentError("the grid size must be a power of two of at least four"))
    reversal = Vector{Int}(undef,n)
    j = 0
    for i in 0:n-1
        reversal[i+1] = j+1
        bit = n >> 1
        while bit > 0 && (j & bit) != 0
            j ⊻= bit
            bit >>= 1
        end
        j ⊻= bit
    end
    return FourierGrid(reversal, [cispi(-2T(i)/n) for i in 0:n÷2-1])
end

function fourier(grid::FourierGrid{T}, values; inverse=false) where T
    n = length(grid.reversal)
    length(values) == n || throw(DimensionMismatch())
    a = Complex{T}.(values[grid.reversal])
    width = 2
    while width <= n
        half = width ÷ 2
        for base in 1:width:n, j in 0:half-1
            root = grid.roots[1+j*(n÷width)]
            v = (inverse ? conj(root) : root)*a[base+j+half]
            u = a[base+j]
            a[base+j] = u+v
            a[base+j+half] = u-v
        end
        width *= 2
    end
    inverse && (a ./= n)
    return a
end

function cosine_coefficients(grid, y)
    n = length(y)
    c = real.(fourier(grid,y)[1:n÷2+1]) .* (2//n)
    c[1] /= 2
    c[end] /= 2
    return c
end

function cosine_grid(grid::FourierGrid{T}, coeff; derivative=false) where T
    n = length(grid.reversal)
    c = zeros(Complex{T},n)
    for m in 1:n÷2-1
        c[m+1] = (n*coeff[m+1]/2)*(derivative ? im*m : 1)
        c[end-m+1] = conj(c[m+1])
    end
    if !derivative
        c[1] = n*coeff[1]
        c[n÷2+1] = n*coeff[end]
    end
    return real.(fourier(grid,c; inverse=true))
end
