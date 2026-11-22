script_dir = fileparts(mfilename('fullpath'));
addpath(fullfile(script_dir, 'astro_functions'));

clear; close all; clc;

%% Input dataset

use_nb_data_release = true;

if use_nb_data_release
    release_dir = 'F:\Data\Lightsheet\Astrocytes_direction\NB_data_release';
    data_name = 'fish_4';
    data_id = string(data_name);
    folder = fullfile(release_dir, data_name, 'swimming', [data_name, '_processed']);
else
    raw_dir = 'F:\Data\Lightsheet\Astrocytes_direction\';
    data_name = '20240121_2_1';
    date = string(data_name(:, 1:8));
    data_id = string(data_name(:, 1:12));

    VR_dir = convertStringsToChars(strcat(raw_dir, date, '\VR\'));
    folder = strcat(VR_dir, data_id, '_processed');
end

SamplingFreq = 6000;

%% Import swim and synchronization signals

if use_nb_data_release
    load(strcat(folder, '\', data_id, '_right_swim.mat'), 'right_swim');
    load(strcat(folder, '\', data_id, '_left_swim.mat'), 'left_swim');
    filtdata1_full = right_swim;
    filtdata2_full = left_swim;
else
    load(strcat(folder, '\', data_id, '_ch1.mat'), 'ch1');
    load(strcat(folder, '\', data_id, '_ch2.mat'), 'ch2');
    filtdata1_full = filter_data_astrodir2026(ch1);
    filtdata2_full = filter_data_astrodir2026(ch2);
end
load(strcat(folder, '\', data_id, '_orient.mat'), 'orient');
load(strcat(folder, '\', data_id, '_stages.mat'), 'stages');

out_dir = fullfile(fileparts(mfilename('fullpath')), 'figures');
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

swim_sample_window = 1898570:9223790;
swim_sample_window = swim_sample_window(swim_sample_window >= 1 & ...
    swim_sample_window <= min([length(filtdata1_full), length(filtdata2_full), length(orient)]));

swim_baseline_prctile = 70;
swim_scale_prctile = 100;

[swim_ch1_norm, swim_ch1_baseline, swim_ch1_scale] = normalize_swim_trace_01( ...
    filtdata1_full(swim_sample_window), swim_baseline_prctile, swim_scale_prctile);
[swim_ch2_norm, swim_ch2_baseline, swim_ch2_scale] = normalize_swim_trace_01( ...
    filtdata2_full(swim_sample_window), swim_baseline_prctile, swim_scale_prctile);

time_swim_window = swim_sample_window / SamplingFreq;
swim_ch1_mirror_ready = -swim_ch1_norm;
swim_ch2_mirror_ready = swim_ch2_norm;

green_swim = [0.47 0.76 0.36];
pink_swim = [0.83 0.30 0.62];

out_png = Name_File_with_Suffix_astrodir2026(fullfile(out_dir, 'figure4.png'));
full_stim_bar_intervals = collect_stim_on_intervals( ...
    orient, stages, swim_sample_window(1), swim_sample_window(end), SamplingFreq);
plot_bilateral_swim(time_swim_window, swim_ch1_mirror_ready, swim_ch2_mirror_ready, ...
    green_swim, pink_swim, out_png, full_stim_bar_intervals, 25);

fprintf('Saved the Figure 4 overview to %s.\n', char(out_png));
fprintf('right swim baseline/scale: %.6g / %.6g\n', swim_ch1_baseline, swim_ch1_scale);
fprintf('left swim baseline/scale: %.6g / %.6g\n', swim_ch2_baseline, swim_ch2_scale);

function plot_bilateral_swim(time_sec, ch1_up, ch2_down, green_swim, pink_swim, ...
    out_png, stim_bar_intervals, scale_time_s)
fig = figure('Color', 'w', ...
    'Units', 'pixels', ...
    'Position', [250 250 760 420], ...
    'Visible', 'off');
ax = axes(fig, 'Position', [0.12 0.19 0.83 0.73]);
hold(ax, 'on');

plot_stride = max(1, floor(numel(time_sec) / 80000));
plot_idx = 1:plot_stride:numel(time_sec);

has_stim_bar_intervals = ~isempty(stim_bar_intervals);
if has_stim_bar_intervals
    y_patch_bottom = -1.05;
    y_patch_top = 1.05;
    for k = 1:size(stim_bar_intervals, 1)
        patch(ax, ...
            [stim_bar_intervals(k, 1), stim_bar_intervals(k, 2), ...
             stim_bar_intervals(k, 2), stim_bar_intervals(k, 1)], ...
            [y_patch_bottom, y_patch_bottom, y_patch_top, y_patch_top], ...
            [0.2118 0.6118 0.8471], ...
            'FaceAlpha', 0.07, ...
            'EdgeColor', 'none');
    end
end

plot(ax, time_sec(plot_idx), ch1_up(plot_idx), ...
    'Color', green_swim, ...
    'LineWidth', 0.85);
plot(ax, time_sec(plot_idx), ch2_down(plot_idx), ...
    'Color', pink_swim, ...
    'LineWidth', 0.85);
plot(ax, [time_sec(1), time_sec(end)], [0, 0], '-', ...
    'Color', [0.55 0.55 0.55], ...
    'LineWidth', 0.6);

ylim(ax, [-1.08 1.08]);
xlim(ax, [time_sec(1), time_sec(end)]);
draw_time_scale_bar(ax, scale_time_s);
style_axes(ax);

exportgraphics(fig, out_png, ...
    'Resolution', 300, ...
    'BackgroundColor', 'white');
close(fig);
end

function stim_bar_intervals = collect_stim_on_intervals( ...
    orient, stages, window_start, window_end, sampling_freq)
stim_bar_intervals = [];

moving = abs(orient) > 0;
moving_edges = diff([false, moving(:).', false]);
moving_onsets = find(moving_edges == 1);
moving_offsets = find(moving_edges == -1) - 1;

for moving_id = 1:length(moving_onsets)
    onset_sample = moving_onsets(moving_id);
    offset_sample = moving_offsets(moving_id);
    if offset_sample >= window_start && onset_sample <= window_end
        clipped_onset = max(onset_sample, window_start);
        clipped_offset = min(offset_sample, window_end);
        stim_bar_intervals(end + 1, :) = [ ...
            clipped_onset / sampling_freq, ...
            clipped_offset / sampling_freq];
    end
end

moving_bar_duration = [];
if ~isempty(moving_onsets)
    moving_bar_duration = median((moving_offsets - moving_onsets + 1) / sampling_freq);
end
if isempty(moving_bar_duration) || moving_bar_duration <= 0
    moving_bar_duration = 10;
end

initial_dir_id = 1;
if initial_dir_id <= length(stages)
    for trial_id = 1:length(stages(initial_dir_id).onset)
        onset_s = stages(initial_dir_id).onset(trial_id) / sampling_freq;
        offset_s = onset_s + moving_bar_duration;
        if offset_s >= window_start / sampling_freq && onset_s <= window_end / sampling_freq
            clipped_onset_s = max(onset_s, window_start / sampling_freq);
            clipped_offset_s = min(offset_s, window_end / sampling_freq);
            stim_bar_intervals(end + 1, :) = [clipped_onset_s, clipped_offset_s];
        end
    end
end

if ~isempty(stim_bar_intervals)
    stim_bar_intervals = sortrows(stim_bar_intervals, 1);
    stim_bar_intervals = unique(round(stim_bar_intervals * sampling_freq) / sampling_freq, 'rows');
end
end

function style_axes(ax)
set(ax, ...
    'Visible', 'off', ...
    'Box', 'off', ...
    'XTick', [], ...
    'YTick', [], ...
    'FontName', 'Arial', ...
    'FontSize', 12);
grid(ax, 'off');
end

function draw_time_scale_bar(ax, scale_time_s)
x_limits = xlim(ax);
y_limits = ylim(ax);
x_span = x_limits(2) - x_limits(1);
y_span = y_limits(2) - y_limits(1);

x2 = x_limits(2) - 0.04 * x_span;
x1 = x2 - scale_time_s;
y = y_limits(2) - 0.08 * y_span;
text_gap = 0.035 * y_span;

plot(ax, [x1, x2], [y, y], 'k-', ...
    'LineWidth', 1.8, ...
    'Clipping', 'off');
text(ax, (x1 + x2) / 2, y + text_gap, sprintf('%g s', scale_time_s), ...
    'Color', 'k', ...
    'FontName', 'Arial', ...
    'FontSize', 13, ...
    'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'bottom', ...
    'Clipping', 'off');
end

function [y, baseline, scale_value] = normalize_swim_trace_01(x, baseline_prctile, scale_prctile)
x = double(x(:));
finite_mask = isfinite(x);
if ~any(finite_mask)
    y = zeros(size(x));
    baseline = 0;
    scale_value = 1;
    return;
end

baseline = local_percentile(x(finite_mask), baseline_prctile);
y = x - baseline;
y(~isfinite(y)) = 0;
y(y < 0) = 0;

scale_value = local_percentile(y(y > 0), scale_prctile);
if isempty(scale_value) || ~isfinite(scale_value) || scale_value <= 0
    scale_value = max(y);
end
if isempty(scale_value) || ~isfinite(scale_value) || scale_value <= 0
    scale_value = 1;
end

y = min(y / scale_value, 1);
end

function p = local_percentile(x, percentile_value)
x = sort(x(:));
x = x(isfinite(x));
if isempty(x)
    p = [];
    return;
end

idx = round(percentile_value / 100 * numel(x));
idx = max(1, min(numel(x), idx));
p = x(idx);
end
