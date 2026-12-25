#=
struct NormalForm{A,V,S}
  a::A    # Normalizing transformation
  eg::V   # 
  Σ::S
end
=#
function normal(m::DAMap, order::Integer=totalord(m); res=nothing, spin_res=nothing)
  nhv = nhvars(m)
  nv = nvars(m)
  np = nparams(m)
  to = order
  coast = iscoasting(m)

  # 1: Go to parameter-dependent fixed point to first order ONLY!
  # Higher orders will be taken care of in nonlinear part
  #= Idea is following:

  This may be useful: https://www.statlect.com/matrix-algebra/determinant-of-block-matrix

  We have a linear map M = [Mz Mk; 0 I] where Mz corresponds to orbital part and Mk to parameters
  Note that parameters always identity and do not depend on orbital (hence 0 and I)

  Now we seek a transformation A = [A11 A12; 0 I] such that A^-1*M*A = [Mz 0; 0 I] (to make M no longer dependent on parameters)
  We can rewrite this as M*A = A*[Mz 0; 0 I]  as

  [Mz*A11, Mz*A12 + Mk;]   =    [A11*Mz,  A12;]
  [0,      I          ;]        [0,       I  ;]      

  The transformation must be symplectic with determinant 1 and so A11 = I
  We are left with 

  Mz*A12 + Mk = A12
  ->
  A12 = -(Mz-I)^-1*Mk

  For coasting beam, we have

  M = [Mhz   0    Mhk ]
      [Vthz' 1    Vtk']
      [0     0    I   ]

  We seek a transformation

  A = [I     0   Ahk]
      [Ath   1   Atk]
      [0     0   I  ]

  to put the map into the form

  A^-1*M*A = [Mhz  0   0   ]
             [0    1   Utk']
             [0    0   I   ]

  The reason for this is because there is no "time-like" fixed point with coasting beam. However 
  we do transform to a space where the time-like coordinate does not depend on the variables at all.

  =#

  a0 = one(m)
  # Properly set scalar part of map:
  a0.v0 .= m.v0
  setscalar!(a0, getscalar(m))

  if np > 0
    M_hvars = jacobian(m, HVARS)  
    M_hparams = jacobian(m, HPARAMS)
    A0_12 = -matinv(M_hvars-I)*M_hparams
    setray!(a0.v, v_matrix=A0_12, v_matrix_offset=nv) # offset to parameters part

    # if we are coasting, then we need to include the effect of the variables on the time-like coordinate
    # to ensure Poisson bracket does not change
    if coast
      nt = nv
      ndpt = nv+1

      # Parameters part:
      M_cvars = jacobian(m, CVARS)
      M_cparams = jacobian(m, CPARAMS)
      coastrow = M_cvars*A0_12 + M_cparams
      setray!(view(a0.v, nt:nt), v_matrix=coastrow, v_matrix_offset=nv)

      # Variables part:
      # Note that here, because we are only doing first-order, we have exp(F) = I + F
      # And so we can capture this just by adding the Poisson bracket. 
      # But in the nonlinear part (where we "factorise" we have to actually exponentiate
      # the Poisson bracket captured in F to handle this properly.)
      for i in 1:div(nhv, 2)
        TI.seti!(a0.v[nt], TI.geti(a0.v[2*i-1], ndpt), 2*i)
        TI.seti!(a0.v[nt], -TI.geti(a0.v[2*i], ndpt), 2*i-1)
      end
    end
  end

  if to == 0
    return a0
  end

  # 2: Do the linear normal form exactly
  # We calculate the matrix A1 such that inv(A1)*M0*A1 is a rotation matrix
  # of each oscillating plane
  Mt = jacobiant(m, HVARS) # parameters (+ coast) never included
  E = mat_eigen(Mt, phase_modes=false) # Returns eigenvectors with vⱼ'*S*vⱼ = +im for odd j, and -im for even j
  a1_inv_matrix = real(c_jacobian(m, HVARS)*transpose(E.vectors))

  a1 = one(m)
  setray!(a1.v, v_matrix=matinv(a1_inv_matrix))

  # Continue:
  a1i = one(m)
  setray!(a1i.v, v_matrix=a1_inv_matrix)

  c = c_map(m)
  ci = ci_map(m)

  # 3: Go into phasor's basis
  # (the linear maps first: only one composition of m with a map from the right)
  al = a0 ∘ a1 ∘ c
  m1 = (ci ∘ a1i ∘ inv(a0)) ∘ m ∘ al

  # ---- Nonlinear -----
  # 4: Nonlinear algorithm
  # order by order
  # check if tune shift and kill
  R_inv = matinv(jacobian(m1, HVARS)) # R is diagonal matrix
  ri = one(m1)
  setray!(ri.v, v_matrix=R_inv)

  # eg = tunes POTENTIALLY INCLUDING DAMPING!!
  # Cannot just use eigenvalues here, need to get from linear normalized map
  eg = diag(jacobian(ri, HVARS))

  an = one(m1)
  keri = one(m1) # inverse of the current kernel (containing only tune shifts and maybe resonance)
  F =  zero(VectorField, m1)  # VectorField of monomials to remove for this particular order 
  Fker =  zero(VectorField, m1)  # VectorField of tune shifts to keep for this particular order

  ords = similar(m1.v, Int) # monomial orders

  id = one(m1)
  nonl = zero(m1)

  for i in 2:to
    clear!(F)
    clear!(Fker)

    # Here, we have 
    # m1 = ℛexp(K)(ℐ+ϵ²𝒞₂) 
    # get rid of ℛ and the kernel, and get only the leading order to stay in symplectic group
    compose!(nonl, m1, ri ∘ keri, do_spin=false, do_stochastic=false)
    nonli = getord(nonl, i, do_spin=false)
    # now nonli = ϵ²𝒞₂

    # For each variable in the nonlinear map
    for j in 1:nv
      TI.foreach_term(nonli.v[j]) do mono, v
        ords .= mono
        # Tune shifts should be left in the map (kernel) because we cannot remove them
        # if there is damping, we technically could remove them
        if !is_tune_shift(j, ords, nhv) && !is_orbital_resonance(j, ords, nhv, res, spin_res) # then remove it
          ords[j] -= 1
          lam = 1
          for k in 1:nhv # ignore coasting plane
            lam *= eg[k]^ords[k]
          end
          TI.setm!(F.v[j], v/(1-lam), mono)
        else # cannot remove it - add to kernel (if close to res and res is specified it will nearly blow up)
          TI.setm!(Fker.v[j], v, mono)
        end
      end
    end
    
    an = exp(F, an) # = an ∘ ant, with ant = exp(F,id)
    # The kernel is only needed for the next order, the map also for the spin
    if i != to
      keri = keri ∘ exp(-Fker, id) # inverse of exp(Fker,id) ∘ ker
    end
    if i != to || !isnothing(m.q)
      m1 = exp(-F, id) ∘ exp(F, m1) # = inv(ant) ∘ m1 ∘ ant
    end
  end

  a = al ∘ an ∘ ci

  # Fully nonlinear map in regular basis

  if !isnothing(m.q)
    
    # First get the 0th order quaternion to make 
    # orbital quaternion be solely a rotation around 
    # vertical to 0th order:

    # The choice here is 
    # We do a cross product of n0 and yhat:
    n0 = real.(TI.scalar.(vect(m1.q)))
    # normalize to 1 (without a spin rotation on the closed orbit, e.g. without bends, every axis is one)
    n0 = norm(n0) < 1e-14 ? one.(n0) .* SA[0, 1, 0] : n0/norm(n0)
    # -n0 is as good an axis as n0, with the opposite spin tune: the one that points up (or along z,
    # then x, if it is nearly horizontal: not by the sign of a rounding error)
    if n0[abs(n0[2]) > 0.1 ? 2 : abs(n0[3]) > 0.1 ? 3 : 1] < 0
      n0 = -n0
    end
    alpha = acos(n0[2])

    nrm = sqrt(n0[1]^2+n0[3]^2)
    if nrm == 0 # n0 = ±yhat (e.g. a flat ring): any horizontal rotation axis, here x
      qr = Quaternion(cos(alpha/2), sin(alpha/2), 0, 0)
    else
      qr = Quaternion(cos(alpha/2), sin(alpha/2)*n0[3]/nrm, 0, -sin(alpha/2)*n0[1]/nrm)
    end
    # From here on only the spin changes: with maps s that are the identity in the orbital part,
    # m1 ∘ s = (m1.v, m1.q*s.q) and inv(s) ∘ m1 = (m1.v, inv(s.q)(m1.v)*m1.q)
    setscalar!(m1, 0)
    # now concatenate m1:
    qs = setquat!(zero(m1.q), q=qr) # quaternion of the normalizing map
    q1 = inv(qs)*m1.q*qs # == Quaternion(scalar.(Qr*m.q*inv(Qr)))
    # closed orbit spin tune: the angle of the rotation around n0, now along ŷ, negative if n0 was
    # reversed (the angle of (q0, q2), not acos(q0), which has no sign and loses half of the digits
    # where the angle is near 0 or 2π)
    nu0 = 2*atan(real(TI.scalar(q1.q2)), real(TI.scalar(q1.q0)))
    # Now we start killing the spin. The first step is to start with a map 
    # (identity in orbital because we are done with orbital) that does this zero order rotation
    qr_inv = setquat!(zero(m1.q), q=inv(Quaternion(TI.scalar.(q1))))
    # Now store analogous to eg -> egspin
    egspin = SA[cos(nu0)+im*sin(nu0), 1, cos(nu0)-im*sin(nu0)]




    qtmp = zero(q1)
    for i in 1:to
      # get rid of ℛ:
      linandnonl = q1*qr_inv
      # leaves 1st, 2nd, 3rd, etc terms
      
      # linandnonl contains identity quaternion + delta
      # the quaternion can be written as exp(delta) = 1+delta+delta^2 etc
      # We see at the first iteration, linandnonl.q0 contains only second order stuff
      # (not first order). i.e. to leading order the scalar part is cleaned up but the vector
      # part is not (first order stuff here). At the next iteration the q0 part will be only third 
      # order and vector part second order, etc. q0 cleans up itself
      
      # vector part:
      # _s = _something bc I'm only partially understanding this 
      n_s = vect(linandnonl)
      # Now we go into eigen-operators of spin 
      # so we can identify the terms to kill much more easily
      nr_s = MVector(n_s[1]-im*n_s[3], n_s[2], n_s[1]+im*n_s[3])
      nr_s = nr_s ∘ ri
      na = zero.(nr_s)

      # now kill the terms
      for j in 1:3
        TI.foreach_term(nr_s[j]) do mono, v
          all(iszero, mono) && return # (the scalar part is cleaned up already)
          ords .= mono
          # We remove every term in v and z, tune shifts will only be left in y component
          # because of how we defined everything
          # NOTE SPIN RESONANCES WILL HAPPEN WHEN j != 2 SO WE CHECK THAT FIRST!!
          if !is_spin_resonance(j, ords, nhv, res, spin_res) && (j != 2 || !is_tune_shift(j, ords, nhv, true)) # then remove it, note spin components are like hamiltonian
            lam = egspin[j]
            for k in 1:nhv # ignore coasting plane
              lam *= eg[k]^ords[k]
            end
            if abs(1-lam) < 1e-13 && all(k->iszero(ords[k]), 1:nhv) # (a term of the parameters alone)
              abs(v) < 1e-13 && return
              error(LazyString("The spin tune of the closed orbit is a whole number (e.g. 0 without bends) and its spin ",
                               "rotation depends on the parameters: n0 has no derivatives in them there"))
            end
            TI.setm!(na[j], v/(1-lam), mono)
          end
        end
      end
      # Now exit the basis and exponentiate
      n = SA[(na[1]+na[3])/2, na[2], im*(na[1]-na[3])/2]
      qnr = exp(Quaternion(zero(first(n)),n...))

      qs = qs*qnr # put in normalizing map
      if i != to
        TI.compose!(qtmp, inv(qnr), m1.v)
        q1 = qtmp*q1*qnr # kill the terms in m1
      end
    end
    TI.compose!(a.q, qs, ci.v) # = a ∘ c ∘ (I, qs) ∘ ci, a.q is the identity so far
  end

  return real(a)
end


"""
    factorise_a0(a::DAMap)

The first factor `a0` of `factorise(a)` alone: the translation to the parameter dependent fixed
point (the orbit), identity in the variables (for a coasting beam, with the time-like variable
set so that the Poisson bracket does not change). Cheaper than `factorise` when only the orbit is
needed, and the same as its `a0`.
"""
function factorise_a0(a)
  nv = nvars(a)
  nhv = nhvars(a)

  # Simply get parameter dependent part
  a0 = zero(a)
  ords = zeros(Int, nv)
  for i in 1:nv
    TI.par!(a0.v[i], a.v[i], ords)
  end

  if iscoasting(a)
    # At the moment, modulations are NOT implemented  in this package.
    # If modulations AND coasting plane is used, then this computation may disagree with FPP
    # I am not sure which is correct nor if it has been tested in FPP... so if someone wants
    # to implement modulations make sure there is no coasting
    nt = nv
    ndpt = nv+1
    t1 = zero(a0.v[nt])
    t2 = zero(t1)
    x0 = getscalar(a)
    # set the timelike variable so poisson bracket does not change:
    # for the fixed point (dx, dpx, ...)(δ) that is L = Σ (∂dx/∂δ*px - ∂dpx/∂δ*x), linear in the
    # variables. The exponential of the vector field (dx, dpx, ..., L) adds L, and L at the 
    # scalar part of the fixed point, to the timelike variable
    for i in 1:div(nhv, 2)
      TI.deriv!(t1, a0.v[2*i-1], ndpt)
      TI.muldiff!(t2, t1, 2*i)
      TI.add!(a0.v[nt], a0.v[nt], t2)
      TI.mul!(t2, t1, x0[2*i])
      TI.add!(a0.v[nt], a0.v[nt], t2)

      TI.deriv!(t1, a0.v[2*i], ndpt)
      TI.muldiff!(t2, t1, 2*i-1)
      TI.sub!(a0.v[nt], a0.v[nt], t2)
      TI.mul!(t2, t1, x0[2*i-1])
      TI.sub!(a0.v[nt], a0.v[nt], t2)
    end
    # Need to reset the scalar part:
    TI.seti!(a0.v[nt], x0[nt], 0)
  elseif !isnothing(a.s)
    a0.s .= a.s
  end
  add!(a0, a0, I)
  return a0
end

# m without its spin part, and m with the spin part 1 of the type of q (none if q is nothing). Both
# with the TPSs of m, not copies
_orbital(m::DAMap) = DAMap(m.v0, m.v, nothing, m.s)
_unit_spin(m::DAMap, q::Quaternion) = DAMap(m.v0, m.v, one(q), m.s)
_unit_spin(m::DAMap, ::Nothing) = m

# The spin part of a: (I, a.q ∘ inv(a).v)
function _as(a)
  as = one(a)
  TI.compose!(as.q, a.q, inv(a, do_spin=false).v)
  return as
end

# to get dbeta/ddelta, first go to fully nonlinear parameter dependent fixed point
# then calculate lattice functions. Lattice functions will be TPSA and then you
# can extract dbeta/ddelta
# (without the spin part as for Val(false))
function _factorise(a, ::Val{AS}=Val{true}()) where {AS}
  nv = nvars(a)
  nhv = nhvars(a)
  coast = iscoasting(a)

  if AS && !isnothing(a.q)
    as = _as(a)
  end

  a0 = factorise_a0(a)
  # a1t = inv(a0)*a: in the variables a0 is the identity, plus terms that depend on the parameters 
  # only, and for a coasting beam terms linear in the variables in the timelike variable
  a1t = zero(a)
  a1t.v0 .= a.v0
  for i in 1:nhv
    TI.sub!(a1t.v[i], a.v[i], a0.v[i])
    TI.seti!(a1t.v[i], TI.geti(a.v[i], i), i)
    TI.seti!(a1t.v[i], 0, 0)
  end
  if coast
    ords = zeros(Int, nv)
    t1 = TI.par(a0.v[nv], ords)
    t2 = zero(t1)
    TI.sub!(a1t.v[nv], a.v[nv], t1)
    TI.seti!(a1t.v[nv], 0, 0)
    for j in 1:nhv
      ords[j] = 1
      TI.par!(t1, a0.v[nv], ords)
      ords[j] = 0
      TI.mul!(t2, t1, a1t.v[j])
      TI.sub!(a1t.v[nv], a1t.v[nv], t2)
    end
  end
  if !isnothing(a.s)
    M = matinv(jacobian(a0))
    a1t.s .= M*a.s*transpose(M)
  end
  a1 = zero(a1t)

  # Gets the linear part but retains nonlinear parameter dependence
  for i in 1:nhv
    TI.foreach_term(a1t.v[i]) do mono, v
      sum(view(mono, 1:nhv)) == 1 && TI.setm!(a1.v[i], v, mono)
    end
  end

  # for the coasting part need to remove quadratic orbital part:
  if coast
    nt = nv
    TI.foreach_term(a1t.v[nt]) do mono, v
      sum(view(mono, 1:nhv)) <= 2 && TI.setm!(a1.v[nt], v, mono)
    end
    TI.seti!(a1.v[nt], 0, 0)
    TI.seti!(a1.v[nt], 1, nt)
  end

  if !isnothing(a.q)
    setquat!(a1.q, q=I)
  end

  a2 = zero(a1t)
  compose!(a2, inv(a1, do_spin=false), a1t, do_spin=false)

  if !isnothing(a.q)
    setquat!(a2.q, q=I)
  end

  if AS && !isnothing(a.q)
    return (; as=as, a0=a0, a1=a1, a2=a2)
  else
    return (; a0=a0, a1=a1, a2=a2)
  end
end


"""
    is_tune_shift(varidx, ords, nhv, hamiltonian=false)

Checks if the monomial corresponds to a tune shift.

### Input
- `varidx`      -- Current variable index (e.g. 1 is v, 2 is px, etc)
- `ords`        -- Array of monomial index as orders
- `nhv`         -- Number harmonic variables
- `hamiltonian` -- Default is false, if the monomial is in a vector field and not a hamitlonian then this should be false.
"""
function is_tune_shift(varidx, ords, nhv, hamiltonian=false)
  if !hamiltonian
    ords[varidx] -= 1 # have to subtract because using vectorfield and not hamiltonian
  end
  t = 0
 
  # remove it if there are equal powers of hhbar = J

  for k in 1:2:nhv # ignore coasting plane
    t += abs(ords[k]-ords[k+1]) 
  end

  if !hamiltonian
    ords[varidx] += 1 
  end

  if t != 0
    return false # remove it
  else
    return true # keep it in
  end
end

"""
    is_orbital_resonance(varidx, ords, nhv, res, spin_res)

Checks if the monomial corresponds to a particular resonance 
(and resonance in the same family)

Note that for 3*Q_x = integer, we also have 6*Q_x though where 

lambda*(3*Q_x) = integer where lambda*3 <= MAXORD + 1 according to notes
are in the same family and so these must be left in too. These are the same family

each column of resonance corresponds to one res in the family

Each row is a multiple of previous

So For example for the 1*Q_1 + 2*Q_2 + 3*Q_3 = integer resonance:
m = 
[ 1  2  3  ...;
  2  4  6  ...;
  3  6  9  ...];

"""
function is_orbital_resonance(varidx, ords, nhv, res, spin_res)
  if isnothing(res)
    return false
  end

  ords[varidx] -= 1

  for curresidx in 1:size(res, 2) # for each res in the family
    if !isnothing(spin_res) && spin_res[curresidx] != 0
      ords[varidx] += 1
      return false # spin res not orbital res
    end
    t1 = 0
    t2 = 0
    
    for k in 1:2:nhv # ignore coasting plane
      t1 += abs(ords[k]-ords[k+1]+res[div(k+1, 2),curresidx]) 
      t2 += abs(ords[k]-ords[k+1]-res[div(k+1, 2),curresidx]) 
    end
    if t1 == 0 || t2 == 0
      ords[varidx] += 1
      return true # keep it in!
    end
  end
  ords[varidx] += 1
  return false
end

"""

nu_s + j dot Q = n

0*Qx + 1*Qy + 2*Qs = n

IMPORTANT::::
For spin resonances, there is only one resonance
in each resonance family:

m = [0 ;
     1  ]

ms = [1];

In the code, check - of m + ms
"""
function is_spin_resonance(spinidx, ords, nhv, res, spin_res)
  if isnothing(res) && isnothing(spin_res)
    return false
  end

  size(res, 2) == length(spin_res) || error("Number of resonances in spin_res != number of resonances in res")

  for curresidx in 1:size(res, 2) # for each res in the family
    t1 = 0
    t2 = 0
    
    for k in  1:2:nhv # ignore coasting plane
      t1 += abs(ords[k]-ords[k+1]+res[div(k+1, 2),curresidx]) 
      t2 += abs(ords[k]-ords[k+1]-res[div(k+1, 2),curresidx]) 
    end

    m = spin_res[curresidx]
    if spinidx == 1      # i
      if m > 0 && t1 == 0
        return true
      elseif m < 0 && t2 == 0
        return true
      end
    elseif spinidx == 3  # k
      if m > 0 && t2 == 0
        return true
      elseif m < 0 && t1 == 0
        return true
      end
    else                 # j vertical 
      if t1 + abs(m) == 0 || t2 + abs(m) == 0
        return true
      end
    end
  end
  return false
end


function equilibrium_moments(m::DAMap, a::DAMap=normal(m,1))
  !isnothing(m.s) || error("Map does not have stochasticity")
  !all(m.s .== 0) || error("No FD fluctuations in map (m.s .== 0)")

  # Moments Σ transform with map like MΣMᵀ + B 
  # e.g. for m2 ∘ m1:  m.s .= M2*m1.s*transpose(M2) + m2.s
  # This is only linear because this is very complex to higher order not necessary
  # For now we do not include parameters but I'd like to add this later
  # To include parameters later, we would:
  # First must go to parameter-dependent fixed point to all orders (obtained from factorization after 
  # normal form) and then can get the a1 matrix around there
  # tracking code would have to give FD matrix as a function of the parameters

  # Let B = m.s (FD part)
  # We want to find Σ such that Σ = MΣMᵀ + B  (fixed point)
  # very easy to do in phasors basis
  # fixed point transformation does nothing (note a0.s = Bₐ₀ = 0 of course and a0.v is identity in variable but not in parameters)
  # When including parameters, fixed point transformation would have to be fully 
  # nonlinear, probably obtained from factorised `a`
  
  # For now because excluding parameters I do not need a fixed point transformation

  # MΣMᵀ + B  = Σ
  # A₁MA₁⁻¹ A₁Σ A₁ᵀ A₁⁻¹ᵀMᵀA₁ᵀ  + A₁BA₁ᵀ = A₁ΣA₁ᵀ
  # We have R =  A₁MA₁⁻¹ , β = A₁BA₁ᵀ , σ = A₁ΣA₁ᵀ so
  # RσRᵀ + β = σ
  # Now go to phasors and CRC⁻¹=Λ=Λᵀ is diagonal - simple equation
  # Let s = CσC⁻¹ and b = CβCᵀ:
  # ΛsΛ + b = s
  # solve simply

  # for m2 ∘ m1:  m.s .= M2*m1.s*transpose(M2) + m2.s
  C = c_jacobian(m, HVARS)
  CI = ci_jacobian(m, HVARS)
  A = jacobian(a, HVARS)
  AI = matinv(A)
  Λ = CI * AI * jacobian(m, HVARS) * A * C
  b = (CI*AI)*m.s*transpose(CI*AI)

  Σc = (1 ./(1 .- diag(Λ)*transpose(diag(Λ)))) .* b

  # Now take it out of phasor basis
  return real((A*C)*Σc*transpose(A*C))
end

# The logarithms of the dilations dⱼ (one per plane) of the canonisation with damping, as functions 
# of the parameters: as in the linear case Σⱼ det(Aᵢⱼ)*dⱼ² = 1, with the 2x2 blocks Aᵢⱼ of the 
# linear part of a
function log_dilation(a, to)
  nv = nvars(a)
  nd = div(nhvars(a), 2)
  A = [TI.par(a.v[row], [Int(j == col) for j in 1:nv]) for row in 1:2*nd, col in 1:2*nd]
  # A[row,col] lacks the terms whose product with the variable col is not in the TPSA
  cut(t) = foldl(TI.cutdiff, 1:2*nd; init=t)
  dets = [cut(A[2*i-1,2*j-1]*A[2*i,2*j] - A[2*i-1,2*j]*A[2*i,2*j-1])
          for i in 1:nd, j in 1:nd]
  deti = matinv(TI.scalar.(dets))
  d2 = [zero(dets[i,1]) + sum(view(deti, i, :)) for i in 1:nd]
  for _ in 1:to # each iteration is correct to one more order in the parameters
    res = [1 - sum(cut(dets[i,j]*d2[j]) for j in 1:nd) for i in 1:nd]
    for i in 1:nd, j in 1:nd
      d2[i] += deti[i,j]*res[j]
    end
  end
  return [cut(log(d2[i])/2) for i in 1:nd]
end

# The canonisation of the spin (step 4 of the docstring of factorise): a ∘ g with g = (I, exp(-K ŷ)),
# exp(-K ŷ) = (cos K, 0, -sin K, 0), a rotation around y (it commutes with the normal form without damping), K a
# function of the parameters (canonise >= 1) and the amplitudes (2). Changes a to a ∘ g and r (if not
# nothing) to inv(g) ∘ r, and adds the spin phase -K/π to spin_phase.
# The shortest rotation of ŷ to n0 is undefined for n0 = -ŷ (e.g. behind a Siberian snake). Where n0
# points down (n0y < -1/2, away from both n0 = -ŷ and horizontal n0, common in spin rotators) the
# rotation is the half turn around x (ŷ to -ŷ) and then the shortest one of -ŷ to n0: a without the
# half turn is canonised, which reverses the sign of K
function _canonise_spin!(a, r, canonise, spin_phase)
  nv = nvars(a)
  nhv = nhvars(a)
  down = real(TI.scalar(a.q.q0))^2 + real(TI.scalar(a.q.q2))^2 < 1/4 # ((1 + n0y)/2)
  # (g and the half turn are the identity in the orbital part: only quaternions are multiplied)
  q = down ? Quaternion(a.q.q1, -a.q.q0, -a.q.q3, a.q.q2) : a.q # a.q * (0, -1, 0, 0)
  # 1) On the orbit (the variables at 0) the y component of the logarithm of the spin part vanishes
  # with q₂ (a rotation of ŷ to n0 around an axis in the x-z plane): K = atan(q₂, q₀) there, exactly
  if canonise == 0
    K = atan(real(TI.scalar(q.q2)), real(TI.scalar(q.q0)))
  else
    ords = zeros(Int, nv)
    K = atan(TI.par(q.q2, ords), TI.par(q.q0, ords))
  end
  Kphase = K
  if canonise == 2
    # 2) In phasors, the terms of the amplitudes (and the parameters) of the y component of the
    # logarithm: Newton passes with the derivative D₀ with respect to K at 0, each right to one more
    # order. With the spin part (q₀, v) at 0 (q₂ = 0 now): D₀ = α cot(α), α = atan(|v|, q₀)
    q = _rotate_y(q, cos(K), -sin(K))
    qp = Quaternion((SA[q.q0, q.q1, q.q2, q.q3] ∘ c_map(a))...) # in phasors
    q0 = real(TI.scalar(qp.q0))
    v = sqrt(real(TI.scalar(qp.q1))^2 + real(TI.scalar(qp.q3))^2)
    D0 = v == 0 ? 1.0 : atan(v, q0)*q0/v
    Kp = zero(qp.q0)
    dK = zero(Kp)
    mords = similar(a.v, Int)
    for _ in 1:totalord(a)
      Y = qp.q2*_log_quaternion_factor(qp)
      TI.clear!(dK)
      TI.foreach_term(Y) do mono, val
        mords .= mono
        if is_tune_shift(1, mords, nhv, true) && (nv == nhv || mords[nv] == 0)
          TI.setm!(dK, val/D0, mono)
        end
      end
      TI.add!(Kp, Kp, dK)
      qp = _rotate_y(qp, cos(dK), -sin(dK)) # (rotations around y commute)
    end
    K = K + real(Kp ∘ ci_map(a))
    Kphase = Kphase + real(Kp) # (in the phasors, as the phases)
  end
  if down
    K = -K
    Kphase = -Kphase
  end
  isnothing(spin_phase) || _add_spin_phase!(spin_phase, -Kphase/pi)
  C, S = cos(K), sin(K)
  setquat!(a.q, q=_rotate_y(a.q, C, -S)) # a ∘ g
  if !isnothing(r) # inv(g) ∘ r, the spin part of r is 1 before
    if canonise == 2 # (parameters alone are not changed by r)
      C, S = SA[C, S] ∘ r
    end
    setquat!(r.q, q=Quaternion(C, zero(C), S, zero(C)))
  end
  return a
end

# q * (C, 0, S, 0)
function _rotate_y(q, C, S)
  TI.@FastTPSA begin
    q0 = q.q0*C - q.q2*S
    q1 = q.q1*C - q.q3*S
    q2 = q.q2*C + q.q0*S
    q3 = q.q3*C + q.q1*S
  end
  return Quaternion(q0, q1, q2, q3)
end

_add_spin_phase!(p::AbstractVector, x) = (p[1] += x; p)
_add_spin_phase!(p, x) = TI.add!(p, p, x)

"""
    factorise(a::DAMap; canonise=-1, phase=nothing, damping=!isnothing(a.s), damp=nothing,
              spin_phase=nothing, compute_r=Val(true))

Factors the normalising map `a` (e.g. from `normal`) as `a = as ∘ a0 ∘ a1 ∘ a2 ∘ r`, and returns
`(; as, a0, a1, a2, a, r)` with `a` replaced by the canonised map `as ∘ a0 ∘ a1 ∘ a2 = a ∘ inv(r)`
(`as` only with spin, `r` not with `compute_r=Val(false)`):

- `as`: the spin part (identity in the orbit).
- `a0`: the translation to the fixed point, which depends on the parameters (`factorise_a0`).
- `a1`: linear in the variables, with its nonlinear dependence on the parameters.
- `a2`: identity to first order in the variables: the nonlinear part.
- `r`: a map of the form of the normal form, so that `a ∘ inv(r)` normalises too: in phasors each
  zⱼ is multiplied by a function of the amplitudes and the parameters, a rotation of each plane and,
  with damping, a dilation. Without damping `r` commutes with the normal form. With damping it does
  not (a contraction changes the amplitudes), and the coefficients of the amplitudes in the normal
  form depend on the canonisation; the tunes and dampings at amplitude 0 do not. `canonise` chooses
  `r`:
  - `-1`: the identity, i.e. the factors of `a` itself.
  - `0`: a constant linear map that puts the linear part of `a` (parameters at 0) in
    Courant-Snyder form, `A[2i-1,2i] = 0`; for a coasting beam also the linear slip.
  - `1`: as `0` for all values of the parameters: a rotation of each plane by a phase that depends
    on the parameters (for a coasting beam with the timelike terms that keep it symplectic).
  - `2`: as `1`, and also all nonlinear factors of this form: in phasors the terms zⱼ f(J) of
    component j, f a function of the amplitudes Jᵢ = zᵢz̄ᵢ (and the parameters).
    The canonical `a2` has no such terms in its logarithm (a single Lie exponent, as in FPP's
    `c_full_canonise`), and `a` is the same for any normalising map (if `a` is not symplectic,
    only with `damping=true`).
  With `damping`, `r` also has the dilation that makes the 2x2 blocks Aᵢⱼ of the linear part of
  `a` satisfy Σⱼ det(Aᵢⱼ) = 1 (for all values of the parameters if `canonise >= 1`), and for
  `canonise = 2` the dilations that depend on the amplitudes (an error for a coasting beam). An `a`
  that is not symplectic with `damping=false`: for `canonise = 2` `r` has these dilations too, but
  `damp` does not get them.
  With spin (`canonise >= 0`), `r` also has a rotation of the spin around y (the normal form's
  axis) that makes the spin part of `a` canonical: on the orbit (the variables at 0) the
  rotation of ŷ to n0 around an axis in the x-z plane (q₂ = 0), for the parameters at 0 (`0`) or
  all values of the parameters (`1`) (where n0y < -1/2, a half turn around x and then the rotation
  of -ŷ to n0 around an axis in the x-z plane, q₃ = 0: l, m and the spin phase jump where n0y
  crosses -1/2, n and the spin tune do not depend on it); for `canonise = 2` also the y component of
  the logarithm of the spin part in phasors has no terms of the amplitudes (as in FPP's `c_remove_y_rot`). The
  conjugations of ŷ, x̂ and ẑ with the spin part are the invariant frame field n, l and m: one-turn
  periodic functions of phase space (and the parameters). The canonisation chooses l and m (n does
  not depend on it). l0 and m0 exist only on the closed orbit and are not periodic: transported by
  the spin from l0 = l and m0 = m at the start, they are l0 = cos(2πν) l + sin(2πν) m and
  m0 = -sin(2πν) l + cos(2πν) m on the orbit, ν the spin phase advance from the start
  (`spin_phase` of the factorisation of the map from the start ∘ `a`).

`phase` (one TPS or number per plane, and for a coasting beam the slip last) and `damp` (one per
plane) get the phases of `r` in turns (phase/2π) and its damping decrements (minus the logarithms
of its dilations) added: numbers for `canonise = 0`, functions of the parameters for `1`, and also
of the amplitudes for `2`. In phasors `r` takes ζ₂ᵢ₋₁ to ζ₂ᵢ₋₁ exp(-2πi phase[i] - damp[i]).
`spin_phase` (a TPS, or a vector of one number) gets the phase ν of the spin part of `r` added,
the quaternion (cos(πν), 0, -sin(πν), 0), as the phases. All these TPSs are in the PHASOR
variables, not in the variables of `a`: variables 2i-1 and 2i are ζ₂ᵢ₋₁ = (Xᵢ + iPᵢ)/√2 and
ζ₂ᵢ = (Xᵢ - iPᵢ)/√2 of the normalised coordinates Xᵢ, Pᵢ (see `c_map`), and the TPSs depend on
them only through the amplitudes Jᵢ = ζ₂ᵢ₋₁ζ₂ᵢ = (Xᵢ² + Pᵢ²)/2: the coefficient of the monomial
with the exponents (k₁, k₁, k₂, k₂, ...) is that of J₁^k₁ J₂^k₂ ⋯. Factorising `m ∘ a` (the map
over one turn), with `a` already canonised, gives the tunes, the damping decrements and the spin
tune.

Steps for `canonise >= 1`:
1. `r_cs`: the rotation of each plane by the phase φᵢ(parameters) of the linear part of `a`, as the
   exponential of its vector field (for a coasting beam with -dφᵢ/dδ (xᵢ² + pxᵢ²)/2 in the
   timelike variable, and the slip), with damping the dilation `log_dilation`; `a_cs = a ∘ r_cs`.
2. For `canonise = 2`, in phasors: passes that each remove the terms zⱼ f(J) of the logarithm of
   what is left, `b1 ∘ exp(-hr₁) ∘ ... ∘ exp(-hrₙ)` (later passes: the terms that commutators
   give). The part removed is `phi2 = exp(hrₙ) ∘ ... ∘ exp(hr₁)`; if `a` is symplectic the hrₖ
   commute and it is `exp(hr₁ + ... + hrₙ)`, otherwise it is not.
3. The phases and dampings of `phi2`, as functions of the amplitudes in the coordinates of `a`.
4. With spin (also for `canonise = 0`): `a ∘ g`, g the rotation of the spin around y by -2K,
   K = atan(q₂, q₀) on the orbit; for `canonise = 2` in phasors then Newton passes on the terms of
   the amplitudes of the y component of the logarithm.

The phases and dampings come from the map divided by a variable, so they are known to one order
less than the TPSA (the terms they lack are cut, see `TPSAInterface.cutdiff`). For a coasting beam,
step 1 adds -dφᵢ/dδ (xᵢ² + pxᵢ²)/2 to the timelike variable. Its terms xᵢ²p and pxᵢ²p (p a monomial
of δ and the parameters) for which `p*δ*xᵢ` is not in the TPSA (e.g. p of order po, if δ is a
parameter) lack the terms of dφᵢ/dδ that need higher orders: they differ from those of a TPSA with
higher orders by a function of the amplitudes and δ, which commutes with the normal form, so
conjugations with `a` are right (cutting them would not be). For `canonise = 2` the slip
(`phase[end]`) lacks the same terms Jᵢp, and they are not cut. To have these terms, give δ one order
more.
"""
function factorise(
  a::DAMap;
  canonise::Integer=-1, # 0 = fully linear, 1 = linear w parameters, 2 = fully nonlinear
  phase=nothing, 
  damping::Bool=!isnothing(a.s),
  damp=nothing,
  spin_phase=nothing,
  compute_r::Val{CR}=Val{true}()
) where {CR}
  nv = nvars(a)
  nhv = nhvars(a)
  coast = iscoasting(a)
  spin = !isnothing(a.q)
  !isnothing(spin_phase) && !spin && error("`spin_phase` needs a map with spin")

  if canonise == -1
    fac = merge(_factorise(a), (; a=a))
    return CR ? merge(fac, (; r=one(a))) : fac
  end

  if canonise == 0 # ONLY LINEAR!
    a_matrix = real.(jacobian(a, VARS))
    canoniser = one(a)
    for i in 1:div(nhv, 2) # for each harmonic oscillator
      t = sqrt(a_matrix[2*i-1,2*i-1]^2 + a_matrix[2*i-1,2*i]^2)
      cphi = a_matrix[2*i-1,2*i-1]/t
      sphi = a_matrix[2*i-1,2*i]/t
      if sphi*a_matrix[2*i-1,2*i] + cphi*a_matrix[2*i-1,2*i-1] < 0
        cphi = -cphi
        sphi = -sphi
      end
      TI.seti!(canoniser.v[2*i-1],  cphi, 2*i-1)
      TI.seti!(canoniser.v[2*i],    cphi, 2*i)
      TI.seti!(canoniser.v[2*i-1], -sphi, 2*i)
      TI.seti!(canoniser.v[2*i],    sphi, 2*i-1)
      
      if !isnothing(phase)
        phase[i] += atan(sphi,cphi)/(2*pi)
      end
    end

    if coast
      nt = nv
      ndpt = nv + 1
      TI.seti!(canoniser.v[nt], 1, nt)
      TI.seti!(canoniser.v[ndpt], 1, ndpt)
      TI.seti!(canoniser.v[nt], -TI.geti(a.v[nt], ndpt), ndpt)
      if !isnothing(phase)
        phase[end] += TI.geti(a.v[nt], ndpt)
      end
    end

    # Now we have rotated a so that a_12, a_34, a_56, etc are 0 (Courant Snyder)
    # But if we have damping, we also have
    # A*S*transpose(A) != S
    # We can multiply the normalizing map A by some dilation to make it so that, 
    # even though we don't have exactly A*S*transpose(A) == S, that 
    # we atleast have (A*S*transpose(A))[1,2] == 1, (A*S*transpose(A))[2,1] == -1, etc 
    # NOTE THAT THIS IS NOT 0 FOR "SYMPLECTIC ANGLE" BETWEEN EIGENVECTORS THO!

    # note that with damping we have M as
    # A*Λ*R*A^-1  where R is the amplitude dependent rotation (diagonal matrix with 
    # complex values on unit circle) and Λ is a diagonal matrix with real values 
    # which correspond to the damping (same in each plane, Diagonal(lambda1, lambda1, lambda2, lambda2, etc)

    # Basically want to multiply the matrix A by some diagonal real matrix D so that
    # (AD)*S*transpose(AD) = S
    # So we have to include this in the canoniser
    if damping
      if coast
        error("Canonization including damping and coasting beam is not supported")
      end
      #a_matrix = jacobian(a, VARS)*jacobian(canoniser, VARS)
      tmp = block_det(a, a_matrix) 
      tmp2 = matinv(tmp)

      dampt = sqrt.(sum(tmp2, dims=2))
      Λi = double_diag(dampt)
      # now multiply canoniser matrix by this one
      a_rot = jacobian(canoniser, VARS)*Λi
      if !isnothing(damp)
        damp .+= log.(dampt)
      end
      setray!(canoniser.v, v_matrix=a_rot)
    end
    a_cs = a ∘ canoniser
    r = CR ? inv(canoniser) : nothing
    spin && _canonise_spin!(a_cs, r, canonise, spin_phase)
    fac = merge(_factorise(a_cs), (; a=a_cs))
    return CR ? merge(fac, (; r=r)) : fac
  end

  # canonise >= 1:

  # 1) r_cs, including its nonlinear dependence on the parameters (step 1 of the docstring)
  to = totalord(a)
  # For nonlinear case we have to exponentiate to ensure symplecticity
  id = one(a)
  lin_canoniser = one(a) # linear part separately to speed up exponent
  canoniserf = zero(VectorField, a)
  for i in 1:div(nhv, 2) # for each harmonic oscillator
    # Need to include parameter dependence if nonlinear, so "var-par"
    t1 = TI.par(a.v[2*i-1], [Int(j == 2*i-1) for j in 1:nv])
    t2 = TI.par(a.v[2*i-1], [Int(j == 2*i) for j in 1:nv])
    # t1, t2 lack the terms whose product with the variable 2*i-1, 2*i is not in the TPSA
    cut(t) = TI.cutdiff(TI.cutdiff(t, 2*i-1), 2*i)
    t = cut(sqrt(cut(t1^2)+cut(t2^2)))
    cphi = cut(t1/t)
    sphi = cut(t2/t)
    if TI.scalar(sphi)*TI.scalar(t2) + TI.scalar(cphi)*TI.scalar(t1) < 0
      cphi = -cphi
      sphi = -sphi
    end
    phi = cut(atan(sphi,cphi))

    TI.seti!(lin_canoniser.v[2*i-1], TI.scalar( cphi), 2*i-1)
    TI.seti!(lin_canoniser.v[2*i],   TI.scalar( cphi), 2*i)
    TI.seti!(lin_canoniser.v[2*i-1], TI.scalar(-sphi), 2*i)
    TI.seti!(lin_canoniser.v[2*i],   TI.scalar( sphi), 2*i-1)

    if !isnothing(phase)
      TI.add!(phase[i], phase[i], phi/(2*pi))
    end

    TI.seti!(phi, 0, 0) # set scalar part to zero bc linear canonization separate
    TI.muldiff!(canoniserf.v[2*i-1], -phi, 2*i)
    TI.muldiff!(canoniserf.v[2*i],  phi, 2*i-1)
  end

  if coast
    nt = nv
    ndpt = nv + 1
    
    TI.clear!(canoniserf.v[nt])
    tmp1 = zero(canoniserf.v[nt])
    tmp2 = zero(canoniserf.v[nt])
    # set the timelike variable so poisson bracket does not change
    # have :mu_x(delta)(x^2+px^2) + mu_y(delta)(y^2+py^2):
    # so for time like variable we have 
    # -\partial_\delta  (mu_x(delta)(x^2+px^2) + mu_y(delta)(y^2+py^2))
    # = -dmu_x/ddelta*(x^2+px^2) - dmu_y/ddelta(y^2+py^2)
    for i in 1:div(nhv, 2)
      TI.deriv!(tmp1, canoniserf.v[2*i-1], ndpt)
      TI.muldiff!(tmp2, tmp1, 2*i)
      TI.div!(tmp2, tmp2, 2)
      TI.add!(canoniserf.v[nt], canoniserf.v[nt], tmp2)

      TI.deriv!(tmp1, canoniserf.v[2*i], ndpt)
      TI.muldiff!(tmp2, tmp1, 2*i-1)
      TI.div!(tmp2, tmp2, 2)
      TI.sub!(canoniserf.v[nt], canoniserf.v[nt], tmp2)
    end
            
    # get delta dependent part only
    # this makes sure doesn't blow up, have to remove
    slip = TI.par(a.v[nt], zeros(Int, nv))
    TI.seti!(slip, 0, 0)
    if canonise == 1 && !isnothing(phase)
      TI.add!(phase[end], phase[end], slip)
    end
    TI.seti!(lin_canoniser.v[nt], 1, nt)
    TI.seti!(lin_canoniser.v[ndpt], 1, ndpt)
    TI.seti!(lin_canoniser.v[nt], -TI.geti(slip, ndpt), ndpt)
    
    # set linear part to zero for nonlinear part
    TI.seti!(slip, 0, ndpt)
    TI.add!(canoniserf.v[nt], canoniserf.v[nt], -slip)
  end

  if damping
    if coast
      error("Canonization including damping and coasting beam is not supported")
    end
    logds = log_dilation(a, to)
    for i in 1:div(nhv, 2)
      logd = logds[i]
      if !isnothing(damp)
        TI.add!(damp[i], damp[i], logd)
      end
      # (commutes with the rotation)
      for j in 2*i-1:2*i
        TI.mul!(lin_canoniser.v[j], lin_canoniser.v[j], exp(TI.scalar(logd)))
      end
      TI.seti!(logd, 0, 0)
      for j in 2*i-1:2*i
        TI.add!(canoniserf.v[j], canoniserf.v[j], TI.muldiff(logd, j))
      end
    end
  end

  r_cs = lin_canoniser ∘ exp(canoniserf, id)
  a_cs = a ∘ r_cs
  if canonise == 1
    r = CR ? inv(r_cs) : nothing
    spin && _canonise_spin!(a_cs, r, canonise, spin_phase)
    fac = merge(_factorise(a_cs), (; a=a_cs))
    return CR ? merge(fac, (; r=r)) : fac
  elseif canonise != 2
    error("`canonise` keyword argument to `factorise` must be an integer between -1 and 2")
  end
  fac = _factorise(a_cs, Val{false}()) # (as of the canonised a: step 4)

  # 2) canonise = 2: the nonlinear factors of the form of the normal form (step 2)
  # Go into phasor basis (the spin part of all these maps is 1: without it):
  c = c_map(_orbital(r_cs))
  ci = ci_map(_orbital(r_cs))
  b1 = ci ∘ _orbital(fac.a2) ∘ c

  ords = similar(a.v, Int) # monomial orders
  id = one(b1)

  hr =  zero(VectorField, b1)  # VectorField of monomials to remove for this particular order 
  # The terms zⱼ f(J) (is_tune_shift) of the logarithm, removed pass after pass (step 2 of the
  # docstring): b1 ∘ exp(-hr₁) ∘ ... ∘ exp(-hrₙ), with exp(F, m) = m ∘ exp(F), so
  # phi2 = exp(hrₙ) ∘ ... ∘ exp(hr₁). If a is not symplectic the hrₖ do not commute
  phi2 = one(b1)
  for _ in 1:to
    h = log(b1)
    clear!(hr)
    for j in 1:nv
      TI.foreach_term(h.v[j]) do mono, v
        ords .= mono
        is_tune_shift(j, ords, nhv) && TI.setm!(hr.v[j], v, mono)
      end
      TI.seti!(hr.v[j], 0, 0)
    end
    b1 = exp(-hr, b1)
    phi2 = exp(hr, id) ∘ phi2
  end
  # (with the spin part 1 again)
  fac = merge(fac, (; a2=_unit_spin(real(c ∘ b1 ∘ ci), a.q)))
  r_nonl = _unit_spin(real(c ∘ phi2 ∘ ci), a.q)
  # (also needed for the phase of a coasting beam)
  r = CR || (coast && !isnothing(phase)) ? r_nonl ∘ inv(r_cs) : nothing

  # 3) The phases and dampings of phi2 (step 3)
  # With damping phi2 also has a dilation that depends on the amplitudes. Both are functions of the
  # amplitudes in the coordinates of the input a, which the dilation in r_cs changes
  to_cs = damping ? ci ∘ inv(_orbital(r_cs)) ∘ c : nothing
  for i in 1:div(nhv, 2)
    isnothing(phase) && isnothing(damp) && break
    rho = TI.divdiff(phi2.v[2*i-1], 2*i-1)
    if damping
      rho = rho ∘ to_cs
      if !isnothing(damp)
        TI.add!(damp[i], damp[i], -TI.cutdiff(real(log(rho)), 2*i-1))
      end
    end
    if !isnothing(phase)
      TI.add!(phase[i], phase[i], -TI.cutdiff(angle(rho)/(2*pi), 2*i-1))
    end
  end
  if !isnothing(phase)
    if coast
      TI.add!(phase[end], phase[end], real((ci ∘ _orbital(r) ∘ c).v[nt]))
      TI.seti!(phase[end], 0, nt)
    end
  end
  # 4) The spin
  a_c = a_cs ∘ inv(r_nonl)
  if spin
    _canonise_spin!(a_c, CR ? r : nothing, canonise, spin_phase)
    fac = merge((; as=_as(a_c)), fac) # (first, as from _factorise)
  end
  fac = merge(fac, (; a=a_c))
  return CR ? merge(fac, (; r=r)) : fac
end

# This can help give you the fixed point
function calc_Hr(m, n, res)
  a = n.a
  c = c_map(m)
  R = inv(c) ∘ inv(a) ∘ m ∘ a ∘ c
  
  # This could be old ----------------- 
  # Now we want to refactorise the map as
  # R = exp(-:p*2*pi/|mr|^2 * mr dot J :)*Rc
  # Eq 5.16 in EYB
  # Then log(Rc) is :Hr: which you can use to calculate the fixed point
  # --------------------------------
  
  # First we have to rotate back 
  # We can use any res in the res family, so just use first
  # need to get tunes around -0.5, 0.5
  mu = imag.(log.(n.evals[1:2:end]))

  s = 0
  mr = res[:,1]
  for i in eachindex(mu)
    if abs(mu[i]) > pi
      sgn = sign(mu[i])
      mu[i] = sgn*-2*pi+mu[i]
    end
    s += mr[i]*mu[i]/(2*pi)
  end
  p = round(s)

  # This is more accurate description -----
  # We first have
  # R = exp(-mu dot J)*Nonlinear
  # We want to split this into components parallel and perpendicular 
  # to plane of res, e.g.

  # -mu dot J = -(mu dot mr)/(mr^2)*mr dot J - (mu dot a)/(a^2)*a dot J  
  # where the first term is the parallel to res and second is
  # perpendicular to res (a's are vectors perpendicular to mr)

  # First need to compute -mu dot J as a VectorField
  # Note 3.51 and 3.51 in EBB are incorrect
  # going from vectorfield to hamiltonian etc are NEGATIVE hamilton's equations
  # but some extra stuff because phasors
  # Usually we have dx/dt = -[H,v] = -dH/dp   and dp/dt = -[H,p] = dH/dx 
  # Now with phasors we have dh/dt = -*H,h* = -i*dH/dhbar  and dhbar/dt = -*H,hbar* = i*dH/dh
  # ( eq 44.65 in special Bmad manual)
  # So per eq 44.67 in special Bmad manual we see the vector field needs a factor of i
  # as opposed to regular

  coef = dot(mr, mu)/norm(mr)^2

  F =  zero(VectorField{typeof(m.v),typeof(m.q)}, use=m) 
  for i in eachindex(mu)
    F.v[2*i-1][2*i-1] =  im*mu[i] - (im*coef*mr[i]) 
    F.v[2*i][2*i] =  -im*mu[i] - (-im*coef*mr[i]) 
  end

  # exp(:F:) is now NEGATIVE the perpendicular part
  # this is negative the first term in Eq 5.18 in EYB
  #eturn F
  N_c = exp(F,R)
  #return N_c

  # now remove co-moving map - this is the epsilon thing
  # negative the second term in Eq. 5.18 in EYB
  clear!(F)
  for i in eachindex(mr)
    F.v[2*i-1][2*i-1] = im*p*mr[i]*2*pi/norm(mr)^2
    F.v[2*i][2*i] = -im*p*mr[i]*2*pi/norm(mr)^2
  end
  #return exp(F,N_c)

  # The left over stuff will now give exp(:Hr:)
  #return exp(F,N_c)
  Hr_vec = log(exp(F,N_c))
  return Hr_vec

end


