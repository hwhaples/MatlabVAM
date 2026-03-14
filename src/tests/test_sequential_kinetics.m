classdef test_sequential_kinetics < matlab.unittest.TestCase
    
    methods (Test)
        function test_equivalent_batch_vs_sequential(testCase)
            % Test that a constant-intensity sequence yields exactly the same
            % result as passing the total exposure/time batch method
            
            model = TuKineticModel();
            p = model.default_params();
            
            % Setup an arbitrary intensity array
            I_slice = [5, 10, 15; 0, 20, 25]; % 2x3 spatial grid
            
            % Setup time
            num_slices = 100;
            dt = 0.5;
            t_total = num_slices * dt;
            
            % 3D stack (constant over time)
            I_stack = repmat(I_slice, 1, 1, num_slices);
            
            % Evaluate batch
            alpha_batch = model.evaluate(I_slice, t_total, p);
            
            % Evaluate sequential
            alpha_seq = model.evaluate_sequential(I_stack, dt, p);
            
            % Compare
            testCase.verifyEqual(alpha_seq, alpha_batch, 'AbsTol', 1e-4, ...
                'Sequential evaluation of a constant pulse should match batch evaluation.');
        end
        
        function test_inhibition_delay(testCase)
            % Ensure that if the sum of energy is below E_inhib, alpha is 0
            
            model = TuKineticModel();
            p = model.default_params();
            
            E_in = p.E_inhib; % 4.6 mJ/cm2
            
            I_p = 2.0; % 2 mW/cm2
            dt = 1;
            
            num_slices = 2; % Total E = 4.0 (< 4.6)
            I_stack = repmat(I_p, 1, 1, num_slices);
            
            alpha_seq = model.evaluate_sequential(I_stack, dt, p);
            
            testCase.verifyEqual(alpha_seq, 0, 'Conversion should be exactly 0 if E_inhib is not reached.');
        end
        
        function test_time_varying_pulse(testCase)
            % Test sequential with heavily varying intensities to ensure it
            % tracks varying inputs and doesn't crash
            
            model = TuKineticModel();
            p = model.default_params();
            
            % Grid 1x1, time steps = 10
            I_stack = zeros(1, 1, 10);
            I_stack(1, 1, :) = [0, 5, 0, 20, 0, 50, 0, 10, 0, 0];
            
            dt = 1.0;
            
            alpha_seq = model.evaluate_sequential(I_stack, dt, p);
            
            % Assert it calculates something valid and positive
            testCase.verifyGreaterThan(alpha_seq, 0);
            testCase.verifyLessThanOrEqual(alpha_seq, p.alpha_u);
        end
    end
end
