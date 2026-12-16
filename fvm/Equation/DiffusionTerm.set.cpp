/**
 * Implementation of a general 'SetXXX()' routine for the
 * FVM DiffusionTerm.
 */

// void DiffusionTerm::SetXXX(f) {
//
    const len_t nr = grid->GetNr();
    len_t offset = 0;

    const real_t
        *dr   = grid->GetRadialGrid()->GetDr(),
        *dr_f = grid->GetRadialGrid()->GetDr_f();
    
    // Iterate over interior radial grid points
    for (len_t ir = 0; ir < nr; ir++) {
        const MomentumGrid *mg = grid->GetMomentumGrid(ir);

        const len_t
            np1 = mg->GetNp1(),
            np2 = mg->GetNp2();

        const real_t
            *Vp     = grid->GetVp(ir),
            *Vp_f1  = grid->GetVp_f1(ir),
            *dp1    = mg->GetDp1(),
            *dp2    = mg->GetDp2(),
            *dp1_f  = mg->GetDp1_f(),
            *dp2_f  = mg->GetDp2_f();

        for (len_t j = 0; j < np2; j++) {
            // Keep the signed columns of the radial stencil. Only the row
            // and its inventory change when f(-xi0) is constrained to f(xi0).
            // A flux spanning dp2[j] feeds a cell of width dp2[jr].
            const bool mirrored = grid->IsNegativePitchTrappedIgnorableCell(ir,j);
            if (mirrored && !grid->HasRadialTrappedPassingFaces() &&
                grid->IsTrapped_fr(ir,0,j) && grid->IsTrapped_fr(ir+1,0,j))
                continue;
            const len_t jr = mirrored ? grid->GetMirroredPitchIndex(ir,j) : j;
            const real_t widthRatio = mirrored ? dp2[jr]/dp2[j] : 1;

            for (len_t i = 0; i < np1; i++) {
                real_t S;
                const len_t ij = j*np1 + i;
                const len_t row = offset + jr*np1 + i;
                const real_t vp_ij = Vp[jr*np1+i] * widthRatio;
                /////////////////////////
                // RADIUS
                /////////////////////////
                
                // For the Ions in DREAM the transient term is defined such that the 
                // diffusion coefficients should must be negative to get the correct
                // sign on the diffusion term, which is why we use abs(Drr) here. 
                // This should however probably be reworked in a better way...

                {
                    const real_t drr_i = Drr(ir, i, j, drr);
                    const real_t drr_o = Drr(ir+1, i, j, drr);
                    #define X(K,V) f((K),i,j,(V))
                    // Phi^(r)_{k-1/2}
                    if (drr_i && ir > 0) {
                        // XXX: Here, we explicitly assume that the momentum grids are
                        // the same at all radii, so that p at (ir, i, j) = p at (ir+1, i, j)
                        S = drr_i*grid->RadialFluxWeight(ir,i,j) / (dr[ir]*dr_f[ir-1]*vp_ij);
                        if(set==JACOBIAN_SET_LOWER)
                            S *= 1 - deltaRadialFlux[ir];
                        else if(set==JACOBIAN_SET_CENTER)
                            S *= deltaRadialFlux[ir];
                        else if(set==JACOBIAN_SET_UPPER)
                            S = 0;
                        

                        X(ir-1, -S);
                        X(ir,   +S);
                    }

                    // Phi^(r)_{k+1/2}
                    if (drr_o && ir < nr-1) {
                        // XXX: Here, we explicitly assume that the momentum grids are
                        // the same at all radii, so that p at (ir, i, j) = p at (ir+1, i, j)
                        S = drr_o * grid->RadialFluxWeight(ir+1,i,j) / (dr[ir]*dr_f[ir]*vp_ij);

                        if(set==JACOBIAN_SET_LOWER)
                            S = 0;
                        else if(set==JACOBIAN_SET_CENTER)
                            S *= 1 - deltaRadialFlux[ir+1];
                        else if(set==JACOBIAN_SET_UPPER)
                            S *= deltaRadialFlux[ir+1];

                        X(ir,   +S);
                        X(ir+1, -S);
                    }
                    #undef X
                }
                if (mirrored || set==JACOBIAN_SET_LOWER || set==JACOBIAN_SET_UPPER)
                    continue;
                
                #define X(I,J,V) f(ir,(I),(J),(V))
                /////////////////////////
                // MOMENTUM 1/1
                /////////////////////////
                // Phi^(1)_{i-1/2,j}
                if (i > 0) {
                    S = D11(ir, i, j, d11)*Vp_f1[ij + j] / (dp1[i]*dp1_f[i-1]*vp_ij);
                    X(i-1, j, -S);
                    X(i, j,   +S);
                }

                // Phi^(1)_{i+1/2,j}
                if (i < np1-1) {
                    S = D11(ir, i+1, j, d11)*Vp_f1[ij + j + 1] / (dp1[i]*dp1_f[i]*vp_ij);
                    X(i+1, j, -S);
                    X(i,   j, +S);
                }
                
                /////////////////////////
                // MOMENTUM 2/2
                /////////////////////////
                // Phi^(2)_{i-1/2,j}
                if (j > 0) {
                    S = D22(ir, i, j, d22)*grid->PitchFluxWeight(ir,i,j) / (dp2[j]*dp2_f[j-1]*vp_ij);
                    X(i, j,   +S);
                    X(i, j-1, -S);
                }

                // Phi^(2)_{i+1/2,j}
                if (j < np2-1) {
                    S = D22(ir, i, j+1, d22)*grid->PitchFluxWeight(ir,i,j+1) / (dp2[j]*dp2_f[j]*vp_ij);
                    X(i, j+1, -S);
                    X(i, j,   +S);
                }
                
                /////////////////////////
                // MOMENTUM 1/2
                /////////////////////////
                const real_t d12_i = D12(ir, i, j, d12);
                // Phi^(1)_{i-1/2,j}
                if (d12_i && i > 0 && (j > 0 && j < np2-1)) {
                    S = d12_i * Vp_f1[ij + j] / (dp1[i]*(dp2_f[j]+dp2_f[j-1])*vp_ij);
                    X(i,   j+1, +S);
                    X(i-1, j+1, +S);
                    X(i,   j-1, -S);
                    X(i-1, j-1, -S);
                }

                const real_t d12_o = D12(ir, i+1, j, d12);
                // Phi^(1)_{i+1/2,j}
                if (d12_o && i < np1-1 && (j > 0 && j < np2-1)) {
                    S = d12_o * Vp_f1[ij + j + 1]/(dp1[i]*(dp2_f[j]+dp2_f[j-1])*vp_ij);
                    X(i+1, j+1, -S);
                    X(i,   j+1, -S);
                    X(i+1, j-1, +S);
                    X(i,   j-1, +S);
                }
                
                /////////////////////////
                // MOMENTUM 2/1
                /////////////////////////
                const real_t d21_i = D21(ir, i, j, d21);
                // Phi^(2)_{i,j-1/2}
                if (d21_i && j > 0 && (i > 0 && i < np1-1)) {
                    S = d21_i * grid->PitchFluxWeight(ir,i,j) / (dp2[j]*(dp1_f[i]+dp1_f[i-1])*vp_ij);
                    X(i+1, j-1, +S);
                    X(i+1, j,   +S);
                    X(i-1, j-1, -S);
                    X(i-1, j,   -S);
                }

                const real_t d21_o = D21(ir, i, j+1, d21);
                // Phi^(2)_{i,j+1/2}
                if (d21_o && j < np2-1 && (i > 0 && i < np1-1)) {
                    S = d21_o * grid->PitchFluxWeight(ir,i,j+1) / (dp2[j]*(dp1_f[i]+dp1_f[i-1])*vp_ij);
                    X(i+1, j+1, -S);
                    X(i+1, j,   -S);
                    X(i-1, j+1, +S);
                    X(i-1, j,   +S);
                }
                
                #undef X
            }
        }

        offset += np1*np2;
    }
