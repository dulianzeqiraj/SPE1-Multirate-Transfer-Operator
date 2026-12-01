classdef MultirateMemoryTransferFunction < TransferFunction
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% MULTIRATE MEMORY TRANSFER FUNCTION for the MRST dual-porosity module.
%
% The matrix of a cell is J parallel continua with weights b_k (sum one) and
% dimensionless rates alN_k. The physical rate of mode k in cell i is
% alN_k * rateScale_i, where rateScale_i [1/s] is the inverse capillary time of
% the matrix block of that cell times any stress factor, so the spacing and the
% stress may vary from cell to cell. Each mode carries a memory state m_k
% driven by the fracture water saturation S_wf. Its backward-Euler update,
%
%     m_k^{n+1} = (m_k^n + dt a_k S_wf^{n+1}) / (1 + dt a_k),
%
% is closed form, so eliminating m_k^{n+1} leaves the volumetric exchange rate
%
%     q_v = phi_m sum_k b_k a_k/(1 + dt a_k) (S_wf^{n+1} - m_k^n)     [1/s]
%
% which is implicit in S_wf and adds no unknown. Water enters the matrix at q_v
% and oil leaves it at the same reservoir-volume rate (countercurrent
% imbibition). A second term carries the pressure-driven exchange of a
% compressible system, in the Kazemi form with upstream phase mobilities,
%
%     q_pw = sigma_p (k_rw/mu_w)_up (p_f - p_m),   q_po = sigma_p (k_ro/mu_o)_up (p_f - p_m),
%
% where sigma_p is the shape factor times the matrix permeability
% (dimensionless), given per cell. The surface-volume transfer rates are
%
%     T_w = b_w(p_m) (q_v + q_pw),     T_o = b_o(p_m) (-q_v + q_po),
%
% and they enter the fracture and matrix balances of the module with opposite
% signs, so the two-continuum system conserves each phase exactly.
%
% FORCING. The form above is the convolution of a segregated fracture: the
% modes relax to the fracture saturation. With forcing = 'supply' they relax
% instead to capillary equilibrium, 1 - Sor, at rates scaled by a factor f that
% is close to one wherever the fracture holds water,
%
%     m_k^{n+1} = (m_k^n + dt a_k f (1 - Sor)) / (1 + dt a_k f),
%     q_v = phi_m sum_k b_k a_k f/(1 + dt a_k f) ((1 - Sor) - m_k^n),
%
% which is the limit of a dispersed fracture flow with no capillary pressure
% in the fracture. Both forms have the same response to a full step.
%
% The companion model TwoPhaseOilWaterModelDPMemory stores dt and the memory
% at the start of the step here, and refreshes the memory after convergence.

    properties
        alN          % 1 x J dimensionless rates
        b            % 1 x J weights, normalized to sum to one
        J            % number of modes
        rateScale    % ncells x 1 (or scalar) [1/s]
        sigma_p      % ncells x 1 (or scalar), shape factor times matrix permeability
        dt_current   % step dt [s]
        m_old        % ncells x J memory at the start of the step
        forcing = 'target'   % 'target': modes relax to the fracture saturation;
                             % 'supply': modes relax to 1 - Sor at rates scaled by
                             % f = 3x^2 - 2x^3, x = min(s_f/s0, 1), s_f the normalized fracture saturation
        s0  = 0.1
        Swc = 0.1
        Sor = 0.1
    end

    methods
        function tf = MultirateMemoryTransferFunction(alN, b, rateScale, sigma_p)
            tf = tf@TransferFunction();
            tf.nphases = 2;
            tf.alN = alN(:).';
            bb = b(:).';
            tf.b = bb/sum(bb);
            tf.J = numel(tf.alN);
            tf.rateScale = rateScale;
            if nargin < 4, sigma_p = 0; end
            tf.sigma_p = sigma_p;
        end

        function qv = exchangeRate(tf, sW, phim)
            % volumetric saturation exchange [1/s], implicit in sW
            dt = tf.dt_current; rs = tf.rateScale;
            qv = 0*sW;
            if strcmpi(tf.forcing, 'supply')
                f = tf.supplyFactor(sW);
                for k = 1:tf.J
                    af = (tf.alN(k)*rs).*f;
                    qv = qv + (tf.b(k)*af./(1 + dt*af)).*((1 - tf.Sor) - tf.m_old(:,k));
                end
            else
                for k = 1:tf.J
                    a = tf.alN(k)*rs;
                    qv = qv + (tf.b(k)*a./(1 + dt*a)).*(sW - tf.m_old(:,k));
                end
            end
            qv = phim.*qv;
        end

        function f = supplyFactor(tf, sW)
            % one wherever the fracture holds water, fading smoothly to zero below s0
            x = min(max((sW - tf.Swc)/((1 - tf.Swc - tf.Sor)*tf.s0), 0), 1);
            f = x.^2.*(3 - 2*x);
        end

        function m = updateMemory(tf, SwF, m0, dt)
            rs = tf.rateScale; m = zeros(size(m0));
            if strcmpi(tf.forcing, 'supply')
                f = tf.supplyFactor(SwF);
                for k = 1:tf.J
                    af = (tf.alN(k)*rs).*f;
                    m(:,k) = (m0(:,k) + dt*af*(1 - tf.Sor))./(1 + dt*af);
                end
                return;
            end
            for k = 1:tf.J
                a = tf.alN(k)*rs;
                m(:,k) = (m0(:,k) + dt*a.*SwF)./(1 + dt*a);
            end
        end

        function [Talpha] = calculate_transfer(tf, model, fracture_fields, matrix_fields)
            tf.validate_fracture_matrix_structures(fracture_fields, matrix_fields);
            p   = fracture_fields.pof;
            sW  = fracture_fields.swf;
            pom = matrix_fields.pom;
            swm = matrix_fields.swm;
            assert(~isempty(tf.dt_current) && ~isempty(tf.m_old), ...
                ['MultirateMemoryTransferFunction: dt and memory not set. ', ...
                 'Use TwoPhaseOilWaterModelDPMemory and initialize state.transfer_memory.']);
            qv = tf.exchangeRate(sW, model.rock_matrix.poro);

            qpw = 0; qpo = 0;
            if any(tf.sigma_p > 0)
                [krW, krO]   = model.evaluateRelPerm({sW, 1 - sW});
                [krWm, krOm] = model.evaluateRelPerm({swm, 1 - swm});
                up = (value(p - pom) >= 0);            % fracture is upstream
                muw = model.fluid_matrix.muW(pom);
                muo = model.fluid_matrix.muO(pom);
                lw = (krW.*up + krWm.*(~up))./muw;
                lo = (krO.*up + krOm.*(~up))./muo;
                qpw = tf.sigma_p.*lw.*(p - pom);
                qpo = tf.sigma_p.*lo.*(p - pom);
            end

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
