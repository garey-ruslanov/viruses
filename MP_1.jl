
using DifferentialEquations, Plots

function rightside(u, hist, t, params)
    # params unpacking
    ν, γVF, γVM, γVC, aC, C0, σ, bCE, bm, γMV, M0, αM, bHE, ρHE, bpHE, αHE, bpE, ρE, bEC, αE, E0, bHB, ρHB, bpHB, αHB, Hb0, bpB, ρB, αB, B0, bpP, ρP, αP, P0, ρF, γFV, αF, τHE, τE, τHB, τB, τP = params
    # ξ missing
    ξ = 1.0

    
    @views Vf, C,  Cv, Mv,    He, HeI, E,  Hb, HbI,B,  P,  F = u
    @views _,  _,  _,  Mv_dHE, He_d,_, _,  _,  _,  _,  _,  _ = hist(params, t - τHE)
    @views _,  _,  _,  Mv_dE,  _,  _,  E_d,_,  _,  _,  _,  _ = hist(params, t - τE)
    @views _,  _,  _,  Mv_dHB, _,  _,  _,Hb_d, _,  _,  _,  _ + hist(params, t - τHB)
    @views _,  _,  _,  Mv_dB,  _,  _,  _,  _,  _, B_d, _,  _ = hist(params, t - τB)
    @views _,  _,  _,  Mv_dP,  _,  _,  _,  _,  _,  _, P_d, _ = hist(params, t - τP)


    dVf = ν*(Cv + HbI + HeI) - γVF*Vf*F - γVM*Vf - γVC*Vf*(C + Hb + He)
    dC = aC*(C0 - C) - σ*Vf*C
    dCv = σ*Vf*C - bCE*Cv*E - bm*Cv
    dMv = γMV*M0*Vf - αM*Mv

    # !!! Add delay !!!
    dHe = bHE*(ξ*ρHE*Mv*He - Mv*He) - bpHE*Mv*He*E + αHE*(He0 - He) - σ*Vf*He

    dHeI = σ*Vf*He - bCE*HeI*E - bm*HeI

    # !!! Add delay !!!
    dE = bpE*(ξ*ρE*Mv*He*E - Mv*He*E) - bEC*(Cv + HbI + HeI)*E + αE*(E0 - E)

    # !!! Add delay !!!
    dHb = bHB*(ξ*ρHB*Mv*Hb - Mv*Hb) - bpHB*Mv*Hb*B + αHB*(Hb0 - Hb) - σ*Vf*Hb

    dHbI = σ*Vf*Hb - bCE*HbI*E - bm*HbI

    # !!! Add delay !!!
    dB = bpB*(ξ*ρB*Mv*Hb*B - Mv*Hb*B) + αB*(B0 - B)

    # !!! Add delay !!!
    dP = bpP*ξ*ρP*Mv*Hb*B + αP*(P0 - P)

    dF = ρF*P - γFV*F*Vf - αF*F

    return [dVf, dC, dCv, dMv, dHe, dHeI, dE, dHb, dHbI, dB, dP, dF]
end

