classdef MultirateMemoryTransferFunction < TransferFunction
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% MULTIRATE MEMORY-STATE TRANSFER FUNCTION for the MRST dual-porosity module.
% Fully-implicit AD replacement of the single-rate Kazemi closure: the matrix
% response is the learned multirate spectrum, J parallel modes per cell with
% weights b_k (sum b_k = 1) and rates alpha_k [1/s]. Each mode carries a
% memory state m_k driven by the fracture water saturation S_wf. The
% backward-Euler update of a mode is closed-form,
%     m_k^{n+1} = (m_k^n + dt*alpha_k*S_wf^{n+1}) / (1 + dt*alpha_k),
% so eliminating m_k^{n+1} gives a water transfer rate
%     q_w = phi_m * sum_k b_k*alpha_k/(1+dt*alpha_k) * (S_wf^{n+1} - m_k^n)
% in units 1/s, exactly implicit in S_wf and with NO additional nonlinear
% unknowns. Oil counter-flows volumetrically (imbibition exchange). A small
% single-phase pressure-equilibration term (Kazemi-type, sigma_p*(p_f-p_m))
% keeps the matrix-pressure equation well conditioned; it is apportioned by
% upwinded saturation so it does not bias the saturation exchange.
%
% The companion model TwoPhaseOilWaterModelDPMemory stashes dt_current and
% m_old (ncells x J) here each ministep via prepareTimestep, and refreshes
% state.transfer_memory after convergence. Use with TwoPhaseOilWaterModelDP
% conventions (fields pof/swf/pom/swm; return {water, oil} rates in 1/T).

    properties
        alpha        % 1 x J mode rates [1/s]
        b            % 1 x J mode weights, normalized to sum to 1
        J            % number of modes
        sigma_p      % pressure-equilibration coefficient [m^2/m^2] (perm-folded)
        dt_current   % ministep dt [s], stashed by prepareTimestep
        m_old        % ncells x J memory at the start of the ministep
    end

    methods
        function tf = MultirateMemoryTransferFunction(alpha, b, sigma_p)
            tf = tf@TransferFunction();
            tf.nphases = 2;
            tf.alpha = alpha(:).';
            bb = b(:).';
            tf.b = bb/sum(bb);
            tf.J = numel(tf.alpha);
            if nargin < 3, sigma_p = 0; end
            tf.sigma_p = sigma_p;
        end

        function [Talpha] = calculate_transfer(tf, model, fracture_fields, matrix_fields)
            tf.validate_fracture_matrix_structures(fracture_fields, matrix_fields);
            p   = fracture_fields.pof;
            sW  = fracture_fields.swf;
            pom = matrix_fields.pom;
            swm = matrix_fields.swm;
            assert(~isempty(tf.dt_current) && ~isempty(tf.m_old), ...
                ['MultirateMemoryTransferFunction: dt/memory not stashed. ', ...
                 'Use TwoPhaseOilWaterModelDPMemory and initialize state.transfer_memory.']);
            dt = tf.dt_current;
            phim = model.rock_matrix.poro;

            % multirate saturation exchange [1/s], implicit via the closed form
            qv = 0*sW;
            for k = 1:tf.J
                geff = tf.b(k)*tf.alpha(k)/(1 + dt*tf.alpha(k));
                qv = qv + geff*(sW - tf.m_old(:,k));
            end
            qv = phim.*qv;

            % Kazemi-type single-phase pressure equilibration (keeps the matrix
            % pressure equation regular), split by upwinded saturation
            qpw = 0; qpo = 0;
            if tf.sigma_p > 0
                [krW, krO]   = model.evaluateRelPerm({sW, 1 - sW});
                [krWm, krOm] = model.evaluateRelPerm({swm, 1 - swm});
                up = (value(p - pom) >= 0);
                krwt = krW.*up + krWm.*(~up);
                krot = krO.*up + krOm.*(~up);
                muw = model.fluid_matrix.muW(pom);
                muo = model.fluid_matrix.muO(pom);
                lamt = krwt./muw + krot./muo;
                qp  = tf.sigma_p.*lamt.*(p - pom);
                swu = sW.*up + swm.*(~up);
                qpw = qp.*swu;
                qpo = qp.*(1 - swu);
            end

            % surface-volume conversion (b-factors ~ 1 for weak compressibility)
            bWm = model.fluid_matrix.bW(pom);
            bOm = model.fluid_matrix.bO(pom);
            Talpha{1} = bWm.*( qv + qpw);
            Talpha{2} = bOm.*(-qv + qpo);
        end

        function [] = validate_fracture_matrix_structures(tf, fracture_fields, matrix_fields)
            validate_fracture_matrix_structures@TransferFunction(tf, fracture_fields, matrix_fields);
        end
    end
end
