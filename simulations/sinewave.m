function zhang_memristor_square()
    % Parameters from Table I 
    p.Ron = 1e3;        % 1k Ohm
    p.Roff = 100e3;     % 100k Ohm
    p.D = 3e-9;         % 3nm
    p.muv = 1e-10;      % Average ion mobility
    p.Vp = 0.3;         % VT+
    p.Vn = -0.3;        % VT-
    p.ion = 1;          % Constants for derivative 
    p.ioff = 9e-10;
    p.i0 = 1e-6;
    p.p_win = 1;        % Window function power

    % Time settings
    tspan = [0 20e-6];  % 20 microseconds [cite: 213]
    w0 = 0.05 * p.D;    % Start near Roff [cite: 368]

    % Solve using ode15s (better for "stiff" memristor equations)
% Force steps to be no larger than 0.01 microseconds
options = odeset('RelTol', 1e-6, 'AbsTol', 1e-9, 'MaxStep', 1e-8);
 % Create a vector with points every 0.05 microseconds
tspan = 0:0.05e-6:20e-6; 
[t, w] = ode15s(@(t, w) memristor_ode(t, w, p), tspan, w0, options);

    % Post-process for plotting
    V = arrayfun(@(t) square_input(t), t);
    R = p.Ron * (w ./ p.D) + p.Roff * (1 - (w ./ p.D)); % [cite: 53]

    % Plotting results
    figure;
    subplot(2,1,1);
    plot(t*1e6, V, 'b', 'LineWidth', 1.5);
    ylabel('Voltage (V)'); title('Square Pulse Input'); grid on;
    
    subplot(2,1,2);
    plot(t*1e6, R/1e3, 'b', 'LineWidth', 1.5);
    ylabel('Memristance (k\Omega)'); xlabel('Time (\mu s)'); 
    title('memristor resistance respon'); grid on;
    % --- Add this section after your plot commands ---

% 1. Get current figure and axes handles
% --- Fixed Formatting & Export Section ---
    fig = gcf;
    
    % 1. Set the physical size for a single-column paper (3.5" wide)
    set(fig, 'Units', 'Inches', 'Position', [1, 1, 3.5, 4]); % Slightly taller for two plots

    % 2. Find all axes (both subplots) and apply settings to all of them
    allAxes = findall(fig, 'type', 'axes');
    
    for i = 1:length(allAxes)
        ax = allAxes(i);
        set(ax, 'FontName', 'Helvetica', 'FontSize', 9); % 9pt is standard for subplots
        set(ax, 'LineWidth', 1.0); % Border thickness
        box(ax, 'on');
        grid(ax, 'on');
        set(ax, 'GridLineStyle', ':', 'GridAlpha', 0.4);
    end

    % 3. Thicken all lines in the plots
    set(findall(fig, 'Type', 'Line'), 'LineWidth', 1.2);

    % 4. Tighten the layout so subplots don't overlap or have huge gaps
    % If you have MATLAB R2020b+, this is the magic command:
    % (Note: For older versions, use 'tightfig' or adjust subplots manually)
    % exportgraphics handles "Tight" cropping automatically, so we skip OuterPosition.

    % 5. Export to Vector PDF
    exportgraphics(fig, 'memristor.pdf', 'ContentType', 'vector');

% Optional: Save as EPS (for older LaTeX workflows)
% saveas(fig, 'Zhang_Memristor_Plot.eps', 'epsc');
end

function v = square_input(t)
    % Alternating +1V and -1V pulses [cite: 213]
    if mod(t, 10e-6) < 5e-6
        v = 1.0;
    else
        v = -1.0;
    end
end

function dwdt = memristor_ode(t, w, p)
    v = square_input(t);
    
    % Instantaneous resistance and current [cite: 53]
    R = p.Ron * (w / p.D) + p.Roff * (1 - (w / p.D));
    i = v / R;
    
    % Window function f(w) [cite: 103]
    f_w = 1 - ( (2*w/p.D) - 1 )^(2*p.p_win);
    
    % Threshold Logic (Equation 5) [cite: 113, 147]
    if v > p.Vp
        % Positive bias: resistance decreases 
        % Added 1e-12 to denominator to prevent division by zero
        dwdt = p.muv * (p.Ron/p.D) * (p.ioff / (i - p.i0 + 1e-12)) * f_w;
    elseif v < p.Vn
        % Negative bias: resistance increases [cite: 218]
        dwdt = p.muv * (p.Ron/p.D) * (i / p.ion) * f_w;
    else
        dwdt = 0; % No change within threshold 
    end
    
    % Hard physical bounds for w [cite: 253]
    if (w <= 0 && dwdt < 0) || (w >= p.D && dwdt > 0)
        dwdt = 0;
    end
end