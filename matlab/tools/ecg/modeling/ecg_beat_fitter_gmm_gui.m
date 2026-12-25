function [params, model, error_pct] = ecg_beat_fitter_gmm_gui(ecg_mean, ecg_sd, phase, varargin)
% ecg_beat_fitter_gmm_gui - Interactive fit of a sum of Gaussian kernels (Gaussian mixture model)
%   to an ECG beat in the cardiac phase domain.
%
%   The phase-domain model of ecg_gen_from_phase describes an ECG beat as a
%   sum of Gaussian kernels, x(phase) = sum_i alpha_i *
%   exp(-dtheta_i^2 / (2*b_i^2)), with amplitude alpha_i, angular width b_i
%   and center theta_i (McSharry et al., 2003); one or more kernels per wave
%   (P, Q, R, S, T). The parameters obtained here drive synthetic ECG
%   generators and model-based ECG filters (Sameni et al., 2007). The user
%   places initial kernels on the mean beat, and a least-squares fit
%   (ecg_beat_fitter_gmm, Levenberg-Marquardt) refines all of them; a good
%   initialization avoids the local minima of this non-convex fit.
%
%   The window shows the beat (and its +/-SD band) as a function of the
%   cardiac phase, where the kernels are placed, edited and fitted:
%     - left click on the beat: add a kernel at that phase
%     - drag a kernel marker: move its center (horizontal) and amplitude (vertical)
%     - scroll wheel over a kernel marker: make it wider (scroll down) or narrower (scroll up)
%     - right click on a kernel marker: delete it
%     - Auto: automatic kernel placement and fit (ecg_beat_fitter_gmm_auto_segments)
%     - Optimize (key O): least-squares fit of all kernels (ecg_beat_fitter_gmm)
%     - Undo (key U or Backspace), Reset (key R)
%     - Export (key Enter): close and return the parameters
%     - Cancel (key Esc) or closing the window: close and return []
%   The model, each kernel, the residual, the number of kernels, the model
%   error and the kernel parameters are updated after every action.
%
% Syntax:
%   params = ecg_beat_fitter_gmm_gui(ecg_mean, ecg_sd, phase)
%   params = ecg_beat_fitter_gmm_gui(ecg_mean, ecg_sd, phase, export_name, title)
%   [params, model, error_pct] = ecg_beat_fitter_gmm_gui(ecg_mean, ecg_sd, phase, export_name, title, options)
%
% Inputs:
%   ecg_mean: Mean ECG beat (vector; any amplitude unit), e.g. from
%       avg_beat_calculator_phase_domain.
%   ecg_sd: Standard deviation of the beat (same length and units as ecg_mean;
%       [] for none).
%   phase: Cardiac phase (rad, in [-pi, pi]) of each sample of the beat.
%   export_name (optional): Name of the base-workspace variable that also
%       receives the exported parameters (legacy behaviour; '' for none).
%       Default ([] or omitted): 'OptimumParams'. The model error
%       percentage is also assigned to 'ModelErrorPercentage'.
%   title (optional): Title of the plot. Default: 'Mean ECG beat'.
%   options (optional): Structure with the fields (all optional):
%       init_phases: Initial kernel centers (rad). Each kernel starts with the
%           beat amplitude at its center and a width of 0.04 rad. 'extrema'
%           places the kernels at the prominent extrema of the beat (local
%           maxima and minima with a prominence of at least 10% of the beat
%           range; at most the 8 most prominent).
%       init_params: Initial parameters [alpha_1..L, b_1..L, theta_1..L]:
%           amplitudes (units of ecg_mean), widths (rad) and centers (rad)
%           (overrides init_phases).
%       interactive: true (default) opens the window and waits for Export or
%           Cancel; false fits the initial kernels (if optimize is true) and
%           returns without user interaction.
%       optimize: Fit the initial kernels before returning, in
%           non-interactive mode. Default: true.
%       show: Show the window of the final result in non-interactive mode.
%           Default: false.
%
% Outputs:
%   params: Parameters [alpha_1..L, b_1..L, theta_1..L] (row vector): kernel
%       amplitudes (units of ecg_mean), widths (rad) and centers (rad); [] if
%       cancelled.
%   model: Model of the beat, ecg_gen_from_phase(params, phase), in the
%       sample order, orientation and units of ecg_mean; [] if cancelled.
%   error_pct: Model error percentage (%), 100*mean((ecg_mean - model).^2)/mean(ecg_mean.^2);
%       [] if cancelled.
%
% Notes:
%   - The samples are sorted by phase for display and fitting; the model is
%     returned in the original sample order.
%   - The fit (Optimize) bounds the widths to [1e-3, pi] rad and the centers
%     to [-pi, pi]; the amplitudes are free. Scrolling keeps a width of at
%     least 1e-3 rad. Auto replaces all kernels by the result of
%     ecg_beat_fitter_gmm_auto_segments (default settings).
%   - A new kernel starts with a width of 0.04 rad and the beat amplitude at
%     its phase (linear interpolation, extrapolated outside the phase range).
%   - init_params must have 3*L elements.
%
% Example:
%   % Mean beat of an ECG channel (R peaks in peaks), interactive fit, and a
%   % synthetic ECG with the same phase as the recording
%   [mn, sd, ph] = avg_beat_calculator_phase_domain(ecg, phase_calculator(peaks), 250, 1);
%   params = ecg_beat_fitter_gmm_gui(mn, sd, ph);
%   synthetic = ecg_gen_from_phase(params, phase_calculator(peaks));
%   % Non-interactive: start from the prominent extrema and fit
%   params = ecg_beat_fitter_gmm_gui(mn, sd, ph, [], [], ...
%       struct('init_phases', 'extrema', 'interactive', false));
%
% References:
%   P. E. McSharry, G. D. Clifford, L. Tarassenko and L. A. Smith, "A
%   dynamical model for generating synthetic electrocardiogram signals,"
%   IEEE Transactions on Biomedical Engineering, vol. 50, no. 3,
%   pp. 289-294, 2003, doi:10.1109/TBME.2003.808805.
%   R. Sameni, M. B. Shamsollahi, C. Jutten and G. D. Clifford, "A nonlinear
%   Bayesian filtering framework for ECG denoising," IEEE Transactions on
%   Biomedical Engineering, vol. 54, no. 12, pp. 2172-2185, 2007, doi:10.1109/TBME.2007.897817.
%
% Revision History:
%   2006: First release (ECGBeatFitter, GUIDE figure)
%   2023: Renamed from deprecated version ECGBeatFitter
%   2026: Rewritten without GUIDE (no .fig file): phase axis with the SD band,
%       individual kernels and residual; kernels can be dragged, resized,
%       deleted and placed automatically; undo; live report of the kernel
%       parameters; non-interactive mode. The fit uses ecg_beat_fitter_gmm
%       (no Statistics Toolbox), identical to the Python version. The
%       parameters are returned by the function (and, as before, assigned to
%       the base workspace on Export). init_phases = 'extrema' places the
%       initial kernels at the prominent extrema of the beat.
%   2026: export_name = '' turns the base-workspace export off, as documented
%       (it kept the default name)
%
% Authors:
%   Reza Sameni, 2006-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Optional inputs
export_name = 'OptimumParams';
if nargin > 3 && (ischar(varargin{1}) || isstring(varargin{1}))
    export_name = char(varargin{1}); % '' turns the export off ([] keeps the default)
end
plot_title = 'Mean ECG beat';
if nargin > 4 && ~isempty(varargin{2})
    plot_title = varargin{2};
end
opts = struct;
if nargin > 5 && ~isempty(varargin{3})
    opts = varargin{3};
end

% Beat, SD and phase as rows sorted by phase (order maps back to the samples)
beat = ecg_mean(:)';
ph = phase(:)';
if isempty(ecg_sd)
    sd = zeros(size(beat));
else
    sd = ecg_sd(:)';
end
[ph, order] = sort(ph);
beat = beat(order);
sd = sd(order);

% Kernel state: L x 3 matrix [alpha, b, theta], from init_params or init_phases
K = zeros(0, 3);
if isfield(opts, 'init_params') && ~isempty(opts.init_params)
    p0 = opts.init_params(:)';
    L = length(p0) / 3;
    K = [p0(1 : L)', p0(L + 1 : 2*L)', p0(2*L + 1 : 3*L)'];
elseif isfield(opts, 'init_phases') && ~isempty(opts.init_phases)
    init_phases = opts.init_phases;
    if ischar(init_phases) || isstring(init_phases)
        if ~strcmpi(init_phases, 'extrema')
            error('Unknown init_phases ''%s'' (use phases or ''extrema'').', init_phases);
        end
        init_phases = extrema_phases(beat, ph);
    end
    for th = init_phases(:)'
        K(end + 1, :) = new_kernel(th); %#ok<AGROW>
    end
end
interactive = ~isfield(opts, 'interactive') || isempty(opts.interactive) || opts.interactive;
fit_info = '';
history = {};
exported = false;
h = struct('fig', [], 'drag', 0); % window handles (shared with the nested functions)

% Non-interactive mode: fit the initial kernels and return
if ~interactive
    if (~isfield(opts, 'optimize') || opts.optimize) && ~isempty(K)
        optimize();
    end
    [params, model, error_pct] = result();
    if isfield(opts, 'show') && opts.show
        build_window();
        redraw();
    end
    return
end

% Interactive mode: wait until Export or Cancel resumes execution
build_window();
redraw();
uiwait(h.fig);
if exported
    [params, model, error_pct] = result();
    if ~isempty(export_name)
        assignin('base', export_name, params);
        assignin('base', 'ModelErrorPercentage', error_pct);
    end
else
    params = [];
    model = [];
    error_pct = [];
end
if isvalid(h.fig)
    delete(h.fig);
end

% Model: kernels, parameters and fit (nested functions share the state K)
    function k = new_kernel(theta)
        % Kernel at phase theta: beat amplitude there and an initial width of 0.04 rad
        k = [interp1(ph, beat, theta, 'linear', 'extrap'), 0.04, theta];
    end

    function p = current_params()
        % Kernel matrix K as the parameter vector [alpha, b, theta]
        p = [K(:, 1)', K(:, 2)', K(:, 3)'];
    end

    function [p, m, e] = result()
        % Parameters, model (original sample order and orientation) and error
        p = current_params();
        if isempty(K)
            m = zeros(size(beat));
        else
            m = ecg_gen_from_phase(p, ph);
        end
        m(order) = m; % original sample order
        e = 100 * mean((ecg_mean(:)' - m).^2) / mean(ecg_mean(:)'.^2);
        if iscolumn(ecg_mean)
            m = m';
        end
    end

    function optimize()
        % Least-squares fit of all kernels; widths in [1e-3, pi] rad keep
        % every kernel finite and narrower than the beat, centers in [-pi, pi]
        if isempty(K)
            return
        end
        L = size(K, 1);
        options = struct('lb', [-inf(1, L), 1e-3 * ones(1, L), -pi * ones(1, L)], ...
            'ub', [inf(1, L), pi * ones(1, L), pi * ones(1, L)]);
        [p, ~, ~, info] = ecg_beat_fitter_gmm(beat, ph, current_params(), options);
        K = [p(1 : L)', p(L + 1 : 2*L)', p(2*L + 1 : 3*L)'];
        fit_info = sprintf('fitted (%d iterations)', info.iterations);
    end

% Window: axes for the beat and the residual, buttons and the report panel
    function build_window()
        h.fig = figure('Name', 'ECG beat fitter (sum of Gaussians)', 'NumberTitle', 'off', ...
            'MenuBar', 'none', 'ToolBar', 'figure', 'Units', 'normalized', ...
            'Position', [0.1 0.1 0.75 0.75], 'Color', 'w', 'Pointer', 'crosshair', ...
            'WindowButtonDownFcn', @on_button_down, 'WindowButtonUpFcn', @on_button_up, ...
            'WindowScrollWheelFcn', @on_scroll, 'KeyPressFcn', @on_key, ...
            'CloseRequestFcn', @(~, ~) finish(false));
        h.ax = axes('Parent', h.fig, 'Position', [0.07 0.36 0.66 0.58]);
        h.res = axes('Parent', h.fig, 'Position', [0.07 0.08 0.66 0.2]);
        labels = {'Auto', 'Optimize', 'Undo', 'Reset', 'Export', 'Cancel', 'Help'};
        callbacks = {@(~, ~) do_auto(), @(~, ~) do(@optimize), @(~, ~) undo(), ...
            @(~, ~) do(@reset_kernels), @(~, ~) finish(true), @(~, ~) finish(false), @(~, ~) show_help()};
        for i = 1 : numel(labels)
            uicontrol(h.fig, 'Style', 'pushbutton', 'String', labels{i}, 'Units', 'normalized', ...
                'Position', [0.77 + 0.11*mod(i - 1, 2), 0.88 - 0.065*floor((i - 1)/2), 0.1, 0.05], ...
                'FontSize', 11, 'Callback', callbacks{i});
        end
        h.report = uicontrol(h.fig, 'Style', 'text', 'Units', 'normalized', ...
            'Position', [0.77 0.08 0.21 0.56], 'HorizontalAlignment', 'left', ...
            'FontName', 'FixedWidth', 'FontSize', 10, 'BackgroundColor', [0.96 0.96 0.96]);
        h.drag = 0;
    end

    function redraw()
        % Beat with its SD band, each kernel (dashed) with its marker at
        % (center, amplitude), the model, the residual and the parameter report
        [~, m, e] = result();
        m = m(:)';
        m = m(order);
        cla(h.ax);
        hold(h.ax, 'on');
        if any(sd > 0)
            fill(h.ax, [ph, fliplr(ph)], [beat + sd, fliplr(beat - sd)], [0.85 0.9 1], ...
                'EdgeColor', 'none', 'HitTest', 'off');
        end
        plot(h.ax, ph, beat, 'k', 'LineWidth', 1.5, 'HitTest', 'off');
        colors = lines(max(size(K, 1), 1));
        for i = 1 : size(K, 1)
            plot(h.ax, ph, ecg_gen_from_phase(K(i, :), ph), '--', 'Color', colors(i, :), 'HitTest', 'off');
            plot(h.ax, K(i, 3), K(i, 1), 'o', 'MarkerSize', 9, 'LineWidth', 2, ...
                'MarkerFaceColor', colors(i, :), 'MarkerEdgeColor', 'k', 'HitTest', 'off');
        end
        if ~isempty(K)
            plot(h.ax, ph, m, 'r', 'LineWidth', 2, 'HitTest', 'off');
        end
        hold(h.ax, 'off');
        grid(h.ax, 'on');
        xlim(h.ax, [min(ph), max(ph)]);
        rng_y = [min(beat - sd), max(beat + sd)];
        ylim(h.ax, rng_y + [-0.1 0.1] * max(diff(rng_y), eps));
        ylabel(h.ax, 'Amplitude');
        title(h.ax, plot_title);
        cla(h.res);
        plot(h.res, ph, beat - m, 'Color', [0.4 0.4 0.4], 'HitTest', 'off');
        grid(h.res, 'on');
        xlim(h.res, [min(ph), max(ph)]);
        xlabel(h.res, 'Cardiac phase (rad)');
        ylabel(h.res, 'Residual');
        lines_ = {sprintf('Kernels: %d', size(K, 1)), sprintf('Model error: %.2f %%', e), fit_info, '', ...
            '   alpha      b    theta'};
        for i = 1 : size(K, 1)
            lines_{end + 1} = sprintf('%8.3f %6.3f %8.3f', K(i, 1), K(i, 2), K(i, 3)); %#ok<AGROW>
        end
        lines_ = [lines_, {'', 'Click: add  Drag: move', 'Wheel: width  Right: delete'}];
        set(h.report, 'String', lines_);
    end

% Actions (undoable: the kernel state is pushed on the history first)
    function do(action)
        history{end + 1} = K;
        action();
        redraw();
    end

    function do_auto()
        % Replace the kernels by the automatic placement and fit
        history{end + 1} = K;
        p = ecg_beat_fitter_gmm_auto_segments(beat, ph);
        L = length(p) / 3;
        K = [p(1 : L)', p(L + 1 : 2*L)', p(2*L + 1 : 3*L)'];
        fit_info = 'automatic placement';
        redraw();
    end

    function reset_kernels()
        K = zeros(0, 3);
        fit_info = '';
    end

    function undo()
        if ~isempty(history)
            K = history{end};
            history(end) = [];
            fit_info = '';
            redraw();
        end
    end

    function finish(do_export)
        % Close the window, recording whether the result is exported
        exported = do_export;
        uiresume(h.fig);
        if ~interactive
            delete(h.fig);
        end
    end

    function show_help()
        helpdlg({'ECG beat fitter: a sum of Gaussian kernels in the cardiac phase domain.', '', ...
            'Left click on the beat: add a kernel.', ...
            'Drag a kernel marker: move its center and amplitude.', ...
            'Scroll over a kernel marker: change its width.', ...
            'Right click on a kernel marker: delete it.', ...
            'Auto: automatic kernel placement and fit.', ...
            'Optimize (O): fit all kernels (least squares).', ...
            'Undo (U), Reset (R), Export (Enter), Cancel (Esc).', '', ...
            'Reza Sameni, The Open-Source Electrophysiological Toolbox', ...
            'https://github.com/alphanumericslab/OSET'}, 'ECG beat fitter');
    end

% Mouse and keyboard
    function i = nearest_kernel(pt)
        % Kernel whose marker is within 3% of the axes range of the point, or 0
        i = 0;
        if isempty(K)
            return
        end
        xl = xlim(h.ax);
        yl = ylim(h.ax);
        d = hypot((K(:, 3) - pt(1)) / diff(xl), (K(:, 1) - pt(2)) / diff(yl));
        [dmin, imin] = min(d);
        if dmin < 0.03
            i = imin;
        end
    end

    function pt = axes_point()
        % Pointer position in the beat axes, or [] outside them
        cp = get(h.ax, 'CurrentPoint');
        pt = cp(1, 1 : 2);
        xl = xlim(h.ax);
        yl = ylim(h.ax);
        if pt(1) < xl(1) || pt(1) > xl(2) || pt(2) < yl(1) || pt(2) > yl(2)
            pt = [];
        end
    end

    function on_button_down(~, ~)
        % Left click: drag the kernel under the pointer or add a new one;
        % right click: delete the kernel under the pointer
        pt = axes_point();
        if isempty(pt)
            return
        end
        i = nearest_kernel(pt);
        switch get(h.fig, 'SelectionType')
            case 'normal'
                history{end + 1} = K;
                if i > 0
                    h.drag = i;
                    set(h.fig, 'WindowButtonMotionFcn', @on_motion);
                else
                    K(end + 1, :) = new_kernel(pt(1));
                    fit_info = '';
                    redraw();
                end
            case 'alt'
                if i > 0
                    history{end + 1} = K;
                    K(i, :) = [];
                    fit_info = '';
                    redraw();
                end
        end
    end

    function on_motion(~, ~)
        pt = axes_point();
        if h.drag > 0 && ~isempty(pt)
            K(h.drag, [3 1]) = pt;
            fit_info = '';
            redraw();
        end
    end

    function on_button_up(~, ~)
        h.drag = 0;
        set(h.fig, 'WindowButtonMotionFcn', '');
    end

    function on_scroll(~, event)
        % Each wheel step scales the width by 1.1 (down: wider, up: narrower)
        pt = axes_point();
        if isempty(pt)
            return
        end
        i = nearest_kernel(pt);
        if i > 0
            history{end + 1} = K;
            K(i, 2) = max(K(i, 2) * 1.1^event.VerticalScrollCount, 1e-3);
            fit_info = '';
            redraw();
        end
    end

    function on_key(~, event)
        switch lower(event.Key)
            case 'o'
                do(@optimize);
            case {'u', 'backspace'}
                undo();
            case 'r'
                do(@reset_kernels);
            case 'return'
                finish(true);
            case 'escape'
                finish(false);
        end
    end
end

function th = extrema_phases(beat, ph)
% Phases of the prominent extrema of the beat: local maxima and minima with a
% prominence of at least 10% of the beat range (at most the 8 most prominent)
min_prom = 0.1*(max(beat) - min(beat));
[tf1, p1] = islocalmax(beat, 'MinProminence', min_prom);
[tf2, p2] = islocalmin(beat, 'MinProminence', min_prom);
idx = [find(tf1), find(tf2)];
prom = [p1(tf1), p2(tf2)];
[~, order] = sort(prom, 'descend');
idx = sort(idx(order(1 : min(8, end))));
th = ph(idx);
end
