classdef TwoPhaseOilWaterModelDPMemory < TwoPhaseOilWaterModelDP
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% Dual-porosity oil-water model, fully implicit, whose matrix-fracture closure
% is the multirate memory operator, with an optional coupling of the pore
% volumes to geomechanics.
%
% MEMORY. prepareTimestep hands the step dt and the start-of-step memory to the
% transfer object, and updateAfterConvergence refreshes state.transfer_memory
% with the same closed-form update the residual uses. The field
% state.transfer_memory (ncells x J) is initialized by the driving script.
%
% GEOMECHANICS. With model.geomech empty the pore volumes are those of the
% module. Otherwise getEquations adds to the four balances the accumulation of
% the pore-volume change that the module does not know about:
%
%   fracture   pv_f = geomech.pvfNew at the new time, geomech.pvfOld at the old;
%   matrix     pv_m(p_m) at the new time, geomech.pvmOld at the old, with
%
%     fixed stress   pv_m = pvmOld + betaV (p_m - pmOld) + deltaV - (pvfNew - pvfOld)
%     monolithic     pv_m = pvmOld + alphaV (E (p_m - pInit) - epsOld)
%                           + invNV (p_m - pmOld) - (pvfNew - pvfOld)
%
%   betaV = V (alpha^2/K_dr + 1/N) is the fixed-stress storage, deltaV the
%   correction from the last mechanics solve, alphaV = V alpha, invNV = V/N,
%   and E the linear map from the matrix pressure change to the volumetric
%   strain, obtained by eliminating the displacement. The second form solves
%   flow and mechanics in one Newton loop and is the reference the split is
%   checked against (sectorFI).

    properties
        geomech = [];
    end

    methods
        function model = TwoPhaseOilWaterModelDPMemory(G, rock, fluid, varargin)
            model = model@TwoPhaseOilWaterModelDP(G, rock, fluid, varargin{:});
        end

        function [model, state] = prepareTimestep(model, state, state0, dt, drivingForces)
            [model, state] = prepareTimestep@TwoPhaseOilWaterModelDP(model, state, state0, dt, drivingForces);
            if isa(model.transfer_model_object, 'MultirateMemoryTransferFunction')
                assert(isfield(state0, 'transfer_memory'), ...
                    'TwoPhaseOilWaterModelDPMemory: initialize state.transfer_memory (ncells x J).');
                model.transfer_model_object.dt_current = dt;
                model.transfer_model_object.m_old = state0.transfer_memory;
            end
        end

        function [problem, state] = getEquations(model, state0, state, dt, drivingForces, varargin)
            gm = model.geomech;
            if isempty(gm)
                [problem, state] = getEquations@TwoPhaseOilWaterModelDP(model, state0, state, dt, drivingForces, varargin{:});
                return;
            end
            % the primary variables, read before the module turns them into AD objects
            [p, sW, wellSol, pm, swm] = model.getProps(state, 'pressure', 'water', 'wellsol', ...
                                                       'pressure_matrix', 'water_matrix');
            [p0, sW0, pm0, swm0] = model.getProps(state0, 'pressure', 'water', ...
                                                  'pressure_matrix', 'water_matrix');
            p = value(p); sW = value(sW); pm = value(pm); swm = value(swm);
            p0 = value(p0); sW0 = value(sW0); pm0 = value(pm0); swm0 = value(swm0);
            [problem, state] = getEquations@TwoPhaseOilWaterModelDP(model, state0, state, dt, drivingForces, varargin{:});
            opt = struct('Verbose', false, 'reverseMode', false, 'resOnly', false, 'iteration', -1);
            opt = merge_options(opt, varargin{:});
            if ~opt.resOnly
                wellVars = model.FacilityModel.getAllPrimaryVariables(wellSol);
                [p, sW, pm, swm, wellVars{:}] = model.AutoDiffBackend.initVariablesAD(p, sW, pm, swm, wellVars{:}); %#ok<ASGLU>
            end
            f = model.fluid; fm = model.fluid_matrix;
            pvfRef = model.operators.pv; pvmRef = model.operators.pv_matrix;
            % fracture
            dNew = gm.pvfNew - pvfRef; dOld = gm.pvfOld - pvfRef;
            bW = f.bW(p); bO = f.bO(p); bW0 = f.bW(p0); bO0 = f.bO(p0);
            problem.equations{1} = problem.equations{1} + (1/dt).*(dNew.*bW.*sW - dOld.*bW0.*sW0);
            problem.equations{2} = problem.equations{2} + (1/dt).*(dNew.*bO.*(1-sW) - dOld.*bO0.*(1-sW0));
            % matrix
            switch gm.mode
              case 'fixedstress'
                pvm = gm.pvmOld + gm.betaV.*(pm - gm.pmOld) + gm.deltaV - (gm.pvfNew - gm.pvfOld);
              case 'monolithic'
                pvm = gm.pvmOld + gm.alphaV.*(gm.E*(pm - gm.pInit) - gm.epsOld) ...
                      + gm.invNV.*(pm - gm.pmOld) - (gm.pvfNew - gm.pvfOld);
              otherwise
                error('TwoPhaseOilWaterModelDPMemory: unknown geomechanics mode %s', gm.mode);
            end
            dNewM = pvm - pvmRef; dOldM = gm.pvmOld - pvmRef;
            bWm = fm.bW(pm); bOm = fm.bO(pm); bWm0 = fm.bW(pm0); bOm0 = fm.bO(pm0);
            problem.equations{3} = problem.equations{3} + (1/dt).*(dNewM.*bWm.*swm - dOldM.*bWm0.*swm0);
            problem.equations{4} = problem.equations{4} + (1/dt).*(dNewM.*bOm.*(1-swm) - dOldM.*bOm0.*(1-swm0));
        end

        function [state, report] = updateAfterConvergence(model, state0, state, dt, drivingForces)
            [state, report] = updateAfterConvergence@TwoPhaseOilWaterModelDP(model, state0, state, dt, drivingForces);
            tf = model.transfer_model_object;
            if isa(tf, 'MultirateMemoryTransferFunction')
                state.transfer_memory = tf.updateMemory(state.s(:,1), state0.transfer_memory, dt);
            end
        end
    end
end
