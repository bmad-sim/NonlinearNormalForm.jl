"""
    mat_eigen(mat; sort=true, phase_modes=true)

Given a matrix `mat` with an even number of rows/cols, calculates the eigenvectors 
and eigenvalues. For stable eigenmodes (complex conjugate eigenvector/eigenvalue pairs), 
the eigenvectors are normalized so that `vⱼ'*S*vⱼ = +im` for odd `j`, and `-im` for even `j`.

If `error_unstable` is `true` (default), then an error will be thrown if any mode is unstable.

If `sort` is true, then each eigenvector/eigenvalue pair will be sorted according to the mode 
it best identifies with. A warning will be printed if the mode sorting fails. Mode sorting 
will automatically fail if more than 1 mode is unstable. Default is true.

If `phase_modes` is true, then each stable mode will be multiplied by a phase factor to make 
the first component of that mode (e.g. the x, y, or z component, NOT the px, py, or pz component) 
be fully real. This both makes the eigenvector "pretty", and in this case of weak coupling, ensures 
that `vⱼ'*vⱼ₊₁` for j in (1, 3, 5) has a positive imaginary part so that the eigenvectors/eigenvalues 
for odd `j` are associated with the positive tune and even `j` the negative tune. This 
phase factor is harmless/useless to include in a highly-coupled matrix.

For complex matrices, Julia's `eigen`, which is called by `mat_eigen`, is type-unstable.
"""
function mat_eigen(mat; sort=true, phase_modes=true, error_unstable=true)
  F = eigen(mat)
  F = make_mutable(F)
  low_mat_eigen!(F, sort, phase_modes, error_unstable)
  return F
end

"""
    mat_eigen!(mat; sort=true, phase_modes=true)

Same as `mat_eigen`, but mutates `mat` for speed. See the documentation for `mat_eigen` 
for more details.
"""
function mat_eigen!(mat; sort=true, phase_modes=true, error_unstable=true)
  F = eigen!(mat)
  F = make_mutable(F)
  low_mat_eigen!(F, sort, phase_modes, error_unstable)
  return F
end

function make_mutable(F::Eigen{S,T,U,V}) where {S,T,U,V}
  if U <: SArray
    if V <: SArray
      return Eigen(MVector(F.values), MMatrix(F.vectors))
    else
      return Eigen(MVector(F.values), F.vectors)
    end
  elseif V <: StaticArray
    return Eigen(F.values, MMatrix(F.vectors))
  else
    return Eigen(F.values, F.vectors)
  end
end

function low_mat_eigen!(F, sort, phase_modes, error_unstable)
  # Move unstable modes to the end:
  num_unstable = moveback_unstable!(F)

  if num_unstable > 0 && error_unstable
    error("At least one orbital eigenmode cannot be normalized (v'Sv = 0): it is linearly unstable, or damped but \
           inside a stop band (integer, half-integer or sum resonance)")
  end

  if sort
    # Attempt to locate modes, but do not sort yet!
    # We must first normalize the stable modes before sorting, 
    # but to locate planes we want all eigenvectors to have equivalent norms.
    nv = length(F.values)
    n_modes = div(nv, 2)
    modes = F.values isa StaticArray ? MVector{n_modes,Int}(undef) : Vector{Int}(undef, n_modes)

    # If more than 1 mode is unstable, there is no gaurantee the modes are in pairs, so sorting fails.
    if num_unstable <= 2 && locate_modes!(F.vectors, F.values, sort=false, modes=modes) # Plane locating is successful

      # Normalize stable modes
      @views for i in 1:div(nv-num_unstable, 2)
        normalize_eigenmode!(F.vectors[:,2*i-1:2*i], F.values[2*i-1:2*i], phase_modes ? modes[i] : -1)
      end

      # Sort the eigenmodes
      F.vectors[:,2*modes.-1] = F.vectors[:,1:2:nv]
      F.vectors[:,2*modes] = F.vectors[:,2:2:nv]
      F.values[2*modes.-1] = F.values[1:2:nv]
      F.values[2*modes] = F.values[2:2:nv]

    else # Plane locating is unsuccessful! 
      @warn "Mode sorting of eigenvectors failed; eigenvectors in arbitrary order. Stable modes will be normalized, but no phase factor will be included."
      
      # Normalize stable modes
      @views for i in 1:div(nv-num_unstable, 2)
        normalize_eigenmode!(F.vectors[:,2*i-1:2*i], F.values[2*i-1:2*i], -1)
      end

    end
  else 

    # Normalize the stable modes:
    nv = length(F.values)
    @views for i in 1:div(nv-num_unstable, 2)
      normalize_eigenmode!(F.vectors[:,2*i-1:2*i], F.values[2*i-1:2*i], phase_modes ? i : -1)
    end

  end

  orthogonalize_degenerate_pairs!(F.vectors, F.values; phase_modes)

  return F
end


function Sform(u::AbstractVector, v::AbstractVector)
  n_modes = div(length(u), 2)
  s = zero(promote_type(eltype(u), eltype(v)))
  for i in 1:n_modes
    s += conj(u[2i-1]) * v[2i] - conj(u[2i]) * v[2i-1]
  end
  return s
end

"""
    orthogonalize_degenerate_pairs!(evecs, evals; tol=1e-8, phase_modes=-1)

Given eigenvectors/eigenvalues already sorted into conjugate pairs
(v1,v1*,v2,v2*,...) and already self-normalized (vⱼ'*S*vⱼ = ±im), fix up
ONLY the pairs that share a (numerically) degenerate eigenvalue, making them
mutually S-orthogonal while staying exact eigenvectors. Distinct-eigenvalue
pairs are left untouched (correct whether or not the parent matrix is
symplectic).
"""
function orthogonalize_degenerate_pairs!(evecs::AbstractMatrix, evals::AbstractVector; tol::Real=1e-7, phase_modes::Integer=-1)
    n_modes = div(size(evecs, 1), 2)

    for k in 2:n_modes, j in 1:(k-1)
        # only touch pairs (j,k) that share an eigenvalue
        isapprox(evals[2j-1], evals[2k-1]; atol=tol, rtol=tol) || continue

        vj, vjc = evecs[:, 2j-1], evecs[:, 2j]     # normalized: vj'Svj=+im, vjc'Svjc=-im
        vk = evecs[:, 2k-1]

        # symplectic Gram-Schmidt: remove vk's overlap with mode j
        c1 = -im * Sform(vj,  vk)
        c2 =  im * Sform(vjc, vk)
        vk = vk .- c1 .* vj .- c2 .* vjc

        evecs[:, 2k-1] = vk
        evecs[:, 2k]   = conj.(vk)

        # renormalize this pair (projection changes the self-term magnitude)
        normalize_eigenmode!((@view evecs[:, 2k-1:2k]), (@view evals[2k-1:2k]), phase_modes)
    end
    return evecs, evals
end


"""
    normalize_eigenmode!(evec_pair, eval_pair, phase_mode::Integer=-1)

Normalizes the complex-conjugate eigenvector pair so that `vⱼ'*S*vⱼ = +im` 
for `j=1`, and `-im` for `j=2`. This may involve swapping the complex-conjugate 
eigenvectors/eigenvalues.

If `phase_mode` is set to a particular mode (1, 2, 3), then a phase will be multiplied by the 
eigenvectors to make them "pretty"; the phase will make the first component of that mode (e.g. 
the x, y, or z component) be fully real. This gives the eigenvectors a simple form in the 
weakly-coupled case, with the product `v₁'*v₂` having a positive imaginary part, and ensures the 
odd numbered eigenvector/eigenvalues are associated with the tune and the even numbered ones have 
the negative of the tune. In cases with a lot of coupling, there is no simple way to define the 
positive or negative tune, and multiplying by this phase factor is harmless. See the "Tunes From 
One-Turn Matrix Eigen Analysis" section in the Bmad manual for more details. 
"""
function normalize_eigenmode!(evec_pair, eval_pair, phase_mode::Integer=-1)
  Base.require_one_based_indexing(evec_pair, eval_pair)
  nv = size(evec_pair,1)
  n_modes = div(nv, 2)

  size(evec_pair,2) == 2 || error("Eigenvector pair not provided")
  length(eval_pair) == 2 || error("Eigenvalue pair not provided")

  fnorm = 0
  for i in 1:n_modes # For each mode
    fnorm += 2*imag(conj(evec_pair[2*i-1,1])*evec_pair[2*i,1])
  end
  sgn = sign(fnorm)
  if sgn == -1
    # Flip evals now, evecs will be flipped with sgn
    eval_pair[1], eval_pair[2] = eval_pair[2], eval_pair[1]
    fnorm=1/sqrt(-fnorm)
  else
    fnorm=1/sqrt(fnorm)
  end

  if phase_mode > 0 # Make it "pretty"
    if (abs(evec_pair[2*phase_mode-1,1]) == 0)
      phase = 1
    else
      phase = exp(-sgn*im*angle(evec_pair[2*phase_mode-1,1]))
    end
  else
    phase = 1
  end
  for i in 1:nv
    evec_pair[i,1] = phase*Complex(real(evec_pair[i,1]), sgn*imag(evec_pair[i,1]))*fnorm
    evec_pair[i,2] = conj(phase)*Complex(real(evec_pair[i,2]), sgn*imag(evec_pair[i,2]))*fnorm
  end
  return
end


# Whether v'*S*v = 2i Σ imag(conj(q)*p) is not zero, up to rounding errors and for any units of q and p
function is_normalizable(v)
  T = real(eltype(v))
  vSv = zero(T)
  scale = zero(T)
  for i in 1:div(length(v), 2) # For each mode
    qp = conj(v[2*i-1])*v[2*i]
    vSv += imag(qp)
    scale += abs(qp)
  end
  return abs(vSv) > sqrt(eps(T))*scale
end

"""
    moveback_unstable!(F::Eigen) -> Int

Moves back the eigenvectors `v` that cannot be normalized, those with `v'*S*v = 0`, to the end of 
the `values` and `vectors` arrays in the Eigen struct, and returns their number. These are the 
unstable modes of a symplectic map: those with real eigenvalues, and those of a coupled (sum) resonance, 
whose complex eigenvalues are not on the unit circle. (Where the growth per turn is below about 
`sqrt(eps)` rounding errors decide.) With damping that differs between the planes the modes of a 
sum resonance can be normalized: the one that grows has a negative damping. Damping that makes a mode
inside a stop band stable does not make it normalizable if its eigenvalues are real (integer and 
half-integer resonance), or if both planes are damped equally (sum resonance).

Also: will pair complex conjugates if not already done.

Note that if more than 1 mode is unstable, the pair of eigenvectors corresponding to a mode 
will not necessarily be next to each other at the end of the matrix.
"""
function moveback_unstable!(F::Eigen)
  evecs = F.vectors
  evals = F.values
  Base.require_one_based_indexing(evecs,evals)

  cnt = 0
  nv = size(evals,1)

  for i in 1:nv
    if !is_normalizable(view(evecs, :, i))
      cnt += 1
    elseif cnt != 0
      evals[i-cnt], evals[i] = evals[i], evals[i-cnt]
      for k in 1:nv
        evecs[k,i-cnt], evecs[k,i] = evecs[k,i], evecs[k,i-cnt]
      end
    end
  end

  # Now make sure to pair eigenvectors as complex conjugates
  nmodes = div(nv-cnt, 2)
  for i in 1:nmodes
    if evals[2*i-1] != conj(evals[2*i])
      for j in (2*i+1):(nv-cnt)
        if evals[2*i-1] == conj(evals[j])
          evals[2*i], evals[j] = evals[j], evals[2*i]
          for k in 1:nv
            evecs[k,2*i], evecs[k,j] = evecs[k,j], evecs[k,2*i]
          end
          break
        end
      end
    end
  end
  return cnt
end

"""
    locate_modes!(evecs, evals=nothing; sort=true, modes=nothing)
  
For each mode (every pair of rows in `evecs`), determines the eigenvector (each 
column in `evecs`) with the largest `norm` in that mode. The eigenvectors must 
have dimensionality of 2n, n ∈ ℤ and be next to each other pairs. 

If `sort` is true, then the pairs of eigenvectors are sorted in-place. The eigenvalues will also be 
sorted if `evals` is provided. If `sort` is false, then the `modes` vector is filled with a mapping 
of the current eigenvector position to its mode (index of `modes` is the current eigenvector 
position, and the element at that index in `modes` is the mode that it corresponds to). For 
`sort=true`, `modes == 1:n` after calling this function.

If the mode locating is successful, `true` is returned. For unsuccessful mode locating, 
`false` is returned, `modes` will contain junk, and the eigenvectors/values may be partially sorted.

Assumes the eigenvectors (and eigenvalues if provided) are already in pairs (next to 
each other) starting at the first column.

### Input:
- `evecs`  -- 2n x 2n matrix of eigenvectors already in pairs
- `evals`  -- Vector of length 2n containing the eigenvalues corresponding to the eigenvectors in `evecs`
- `sort`   -- (Optional) kwarg to specify whether or not to sort the eigenvectors, default is true

### Output:
- `ret`    -- Returns true if the mode locating is successful, false if otherwise
- `modes` -- (Optional) kwarg for eigvec -> mode mapping, `length(evecs) == Int(size(evecs,1)/2)`
"""
function locate_modes!(evecs, evals=nothing; sort=true, modes=nothing)
  if isnothing(evals)
    Base.require_one_based_indexing(evecs)
  else
    Base.require_one_based_indexing(evecs,evals)
  end

  # eigenvectors already in pairs
  # we just need to check which has the biggest component
  # nv = number variables
  nv = size(evecs,1)
  n_modes = div(nv, 2)

  if isnothing(modes)
    modes = Vector{Int}(undef, n_modes)
  else
    Base.require_one_based_indexing(modes)
    length(modes) == n_modes || "Incorrect size of modes vector given matrix dimensions"
  end
  modes .= -1

  # For each mode
  for i in 1:n_modes
    maxamp = @views norm(evecs[2*i-1:2*i,1])
    maxidx = 1
    # For each eigenvector
    for j in 2:n_modes
      amp = @views norm(evecs[2*i-1:2*i,2*j-1])
      if amp > maxamp
        maxamp = amp
        maxidx = j
      end
    end
    if modes[maxidx] < 0
      if sort
        # current mode = i
        # eigenvector that should be in that mode = maxidx
        if i != maxidx # then must sort
          if !isnothing(evals) # also sort eigvals
            evals[2*i-1], evals[2*maxidx-1] = evals[2*maxidx-1], evals[2*i-1]
            evals[2*i], evals[2*maxidx] = evals[2*maxidx], evals[2*i]
          end
          for j in 1:nv
            evecs[j,2*i-1], evecs[j,2*maxidx-1] = evecs[j, 2*maxidx-1], evecs[j,2*i-1]
            evecs[j,2*i], evecs[j,2*maxidx] = evecs[j, 2*maxidx], evecs[j,2*i]
          end
        end
        modes[i] = i # sorted
      else
        modes[maxidx] = i
      end
    else
      return false
    end
  end

  return true
end