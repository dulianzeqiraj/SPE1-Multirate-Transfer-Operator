classdef TwoPhaseOilWaterModelDPMemory < TwoPhaseOilWaterModelDP
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% Dual-porosity oil-water model whose matrix-fracture closure is the learned
% MULTIRATE MEMORY operator (MultirateMemoryTransferFunction), fully implicit
% in MRST's AD framework. Two hooks carry the memory:
%   prepareTimestep       stashes the ministep dt and the start-of-step memory
%                         (state0.transfer_memory) on the transfer object, so
%                         calculate_transfer sees them through `model`;
%   updateAfterConvergence refreshes state.transfer_memory with the same
%                         closed-form implicit update used in the residual,
%                         m_k = (m_k0 + dt*alpha_k*S_wf)/(1 + dt*alpha_k),
%                         mirroring the state.sMax mechanism of ad-core.
% The memory field state.transfer_memory (ncells x J) must be initialized in
% the driving script, e.g. repmat(Swc, G.cells.num, J). No extra primary
% variables are introduced.

    methods
        function model = TwoPhaseOilWaterModelDPMemory(G, rock, fluid, varargin)
            model = model@TwoPhaseOilWaterModelDP(G, rock, fluid, varargin{:});
        end

        function [model, state] = prepareTimestep(model, state, state0, dt, drivingForces)
            [model, state] = prepareTimestep@TwoPhaseOilWaterModelDP(model, state, state0, dt, drivingForces);
            assert(isfield(state0, 'transfer_memory'), ...
                'TwoPhaseOilWaterModelDPMemory: initialize state.transfer_memory (ncells x J).');
            model.transfer_model_object.dt_current = dt;
            model.transfer_model_object.m_old = state0.transfer_memory;
        end

        function [state, report] = updateAfterConvergence(model, state0, state, dt, drivingForces)
            [state, report] = updateAfterConvergence@TwoPhaseOilWaterModelDP(model, state0, state, dt, drivingForces);
            tf  = model.transfer_model_object;
            SwF = state.s(:,1);
            m0  = state0.transfer_memory;
            m   = zeros(size(m0));
            for k = 1:tf.J
                m(:,k) = (m0(:,k) + dt*tf.alpha(k)*SwF)./(1 + dt*tf.alpha(k));
            end
            state.transfer_memory = min(max(m, 0), 1);
        end
    end
end
