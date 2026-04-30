% changed by Junlong, 03/08/2025
clear all
echo off
cuttime = 5 * 60;     % cut artifacts, 5s
keeptime = 135 * 60;  % 2h 15min

% Automatically add this script's folder (and subfolders) to path
scriptDir = fileparts(mfilename('fullpath'));
addpath(genpath(scriptDir));

% List all the files that match the pattern in current folder
filenames = dir(fullfile(scriptDir, 'default-25*'));

% Bin parameters
bin_size_minutes    = 10;
total_time_minutes  = keeptime / 60;
bin_edges           = 0:bin_size_minutes:total_time_minutes;
nBins               = length(bin_edges) - 1;

% Preallocate result matrices
peak_matrix           = zeros(length(filenames), nBins);
peak_amplitude_matrix = zeros(length(filenames), nBins);

for i = 1:length(filenames)
    filename = filenames(i).name;
    data     = TDTbin2mat(fullfile(scriptDir, filename));
    
    % Extract channels & sampling rates
    Chan465 = data.streams.x465G.data;
    Chan405 = data.streams.x405G.data;
    fs465   = data.streams.x465G.fs;
    fs405   = data.streams.x405G.fs;
    
    %% Trim & Artifact Removal
    nKeep405  = round(keeptime * fs405);
    nKeep465  = round(keeptime * fs465);
    cutIdx405 = round(cuttime * fs405);
    cutIdx465 = round(cuttime * fs465);

    Chan405 = Chan405(1:nKeep405);
    Chan465 = Chan465(1:nKeep465);
    Chan405(1:cutIdx405) = [];
    Chan465(1:cutIdx465) = [];
    
    %% Filtering
    [b1,a1] = butter(2, 10/(fs405/2), 'low');
    [b2,a2] = butter(2, 10/(fs465/2), 'low');
    filtered_405 = filtfilt(b1, a1, Chan405);
    filtered_465 = filtfilt(b2, a2, Chan465);
    median_filtered_405 = medfilt1(filtered_405, 3);
    median_filtered_465 = medfilt1(filtered_465, 3);
    
    %% Bleaching & Movement Correction
    t405 = (0:length(median_filtered_405)-1)' / fs405;
    fitopts = fitoptions('Method','NonlinearLeastSquares', ...
        'StartPoint',[max(median_filtered_405), max(median_filtered_405)/2, 1,10,min(median_filtered_405)], ...
        'Lower',[0,0,0,0,-Inf], 'Upper',[Inf,Inf,Inf,Inf,Inf]);
    exp2 = fittype('A1*exp(-x/tau1)+A2*exp(-x/tau2)+C', ...
        'coefficients',{'A1','A2','tau1','tau2','C'}, 'independent','x');
    [fitted_curve,~] = fit(t405, double(median_filtered_405), exp2, fitopts);
    scale_start = round(120 * fs465);
    scaletime = mean(median_filtered_465(1:scale_start)) / mean(fitted_curve(t405(1:round(120*fs405))));
    corrected465 = median_filtered_465 ./ (scaletime * fitted_curve(t405));
    
    %% Normalization (Sliding Window Baseline)
    window_size      = 180 * fs465;
    percentile_value = 10;
    step_size        = 1000 * 10;
    baseline = zeros(size(corrected465));
    for j = 1:step_size:length(corrected465)
        s = max(1, j - floor(window_size/2));
        e = min(length(corrected465), j + floor(window_size/2));
        baseline(j:min(j+step_size-1,end)) = prctile(corrected465(s:e), percentile_value);
    end
    Corrected465 = (corrected465 - baseline) ./ baseline * 100;
    tmin = (0:length(Corrected465)-1)' / (fs465 * 60);
    
    %% Peak Detection
    [pks, locs_all, ~, prom] = findpeaks(Corrected465);
    thresh = prctile(prom, 99);
    idxTop = prom >= thresh;
    top_pks      = double(pks(idxTop));
    top_locs_all = locs_all(idxTop);
    locs_min_all = top_locs_all / (fs465 * 60);
    
    %% Self-correlation Filter
    pre_s = 1; post_s = 1;
    pre   = round(pre_s * fs465);
    post  = round(post_s * fs465);
    L     = pre + post + 1;
    traces = zeros(L,0);
    valid  = [];
    for k = 1:length(top_locs_all)
        a = top_locs_all(k) - pre;
        b = top_locs_all(k) + post;
        if a<1 || b>length(Corrected465), continue; end
        seg = Corrected465(a:b);
        if length(seg)==L
            traces(:,end+1) = seg;
            valid(end+1)   = k;
        end
    end
    mean_trace = mean(traces,2,'omitnan');
    cv = corr(traces, mean_trace);
    keep = cv >= 0.7;
    peaks = top_pks(valid(keep));
    locs  = top_locs_all(valid(keep));
    locs_min = locs / (fs465 * 60);
    
    %% Binning Statistics
    peak_matrix(i,:) = histcounts(locs_min, bin_edges);
    bidx = discretize(locs_min, bin_edges);
    validBins  = ~isnan(bidx);
    bidxClean  = bidx(validBins);
    peaksClean = peaks(validBins);
    ampsVec    = accumarray(bidxClean(:), peaksClean(:), [nBins,1], @mean, NaN);
    peak_amplitude_matrix(i,:) = ampsVec';
    
    %% Plot: Raw Trace + Individual Peaks
    figure('Position',[100,100,1100,400]);
    subplot(1,2,1);
    plot(tmin, Corrected465,'b','LineWidth',1); hold on;
    plot(locs_min, peaks,'ro','MarkerSize',6);
    xlabel('Time (min)'); ylabel('ΔF/F (%)');
    title(['Raw Trace & Peaks — ' filename]);
    savefig(fullfile(scriptDir,['RawTracePeaks_' filename '.fig']));
    print('-depsc2', fullfile(scriptDir,['RawTracePeaks_' filename '.eps']));
    
    %% Plot: Bins + Individual Peaks & Mean
    subplot(1,2,2); hold on;
    scatter(bidxClean, peaksClean, 20, 'filled','MarkerFaceAlpha',0.5);
    plot(1:nBins, ampsVec, 'r-o','LineWidth',1.5);
    xlabel('Bin (#10-min)'); ylabel('Peak Amp (%)');
    legend('Individual Peaks','Mean Amp');
    title('Bins Plot');
    savefig(fullfile(scriptDir,['BinPlot_' filename '.fig']));
    print('-depsc2', fullfile(scriptDir,['BinPlot_' filename '.eps']));
    close;
    
    %% Plot: 0-30 min Trace with Peaks
    fig30 = figure('Position',[200,100,600,400]);
    plot(tmin, Corrected465,'b','LineWidth',1); hold on;
    xlim([0 30]);
    ylim([-5 15]);
    yl = ylim;
    for t = bin_size_minutes:bin_size_minutes:30
        line([t t], yl,'Color',[.5 .5 .5],'LineStyle','--','LineWidth',1);
    end
    hbar = 0.06*(yl(2)-yl(1));
    for j = 1:length(locs_min)
        if locs_min(j) <= 30
            line([locs_min(j) locs_min(j)],[yl(2)-hbar yl(2)],'Color','r','LineWidth',1);
        end
    end
    xlabel('Time (min)'); ylabel('ΔF/F (%)');
    title(['0–30 min Trace & Peaks — ' filename]);
    savefig(fullfile(scriptDir,['Trace0_30min_' filename '.fig']));
    print('-depsc2', fullfile(scriptDir,['Trace0_30min_' filename '.eps']));
    close(fig30);
    
    %% Plot: Avg Peak Waveforms ± SEM (Bins 1 & 3)
    selBins = [1 3];
    pre_s   = 0.25; post_s = 0.25;
    pre     = round(pre_s * fs465);
    post    = round(post_s * fs465);
    figAvg  = figure('Position',[200,100,600,400]); hold on;
    for b = selBins
        locs_b = locs(bidxClean==b);
        segs   = zeros(pre+post+1,0);
        for k = 1:length(locs_b)
            p = locs_b(k);
            if p-pre<1||p+post>length(Corrected465), continue; end
            segs(:,end+1) = Corrected465(p-pre:p+post);
        end
        if isempty(segs), continue; end
        mseg = mean(segs,2,'omitnan');
        sseg = std(segs,0,2,'omitnan')/sqrt(size(segs,2));
        tvec = linspace(-pre_s, post_s, size(segs,1));
        plot(tvec, mseg,'LineWidth',1.5,'DisplayName',sprintf('Bin %d',b));
        fill([tvec fliplr(tvec)],[mseg-sseg; flipud(mseg+sseg)],'k','FaceAlpha',0.2,'EdgeColor','none');
    end
    ylim([-5 15]);
    xlabel('Time (s) relative to peak'); ylabel('ΔF/F (%)');
    title(['Avg Peak Waveforms ± SEM — ' filename]);
    legend('show');
    savefig(fullfile(scriptDir,['AvgWave_Bins13_' filename '.fig']));
    print('-dpdf', fullfile(scriptDir,['AvgWave_Bins13_' filename '.pdf']));
    close(figAvg);
    
    %% Plot: Overlapped Peak Traces per Bin
    bidxFilt   = discretize(locs_min, bin_edges);
    tracesFilt = traces(:,keep);
    figC       = figure('Position',[100,100,1400,800]);
    ncols = 4; nrows = ceil(nBins/ncols);
    for b = 1:nBins
        idx_b = find(bidxFilt==b);
        if isempty(idx_b), continue; end
        subplot(nrows,ncols,b); hold on;
        segs = tracesFilt(:, idx_b);
        plot(linspace(-pre_s,post_s,size(segs,1)), segs, 'Color',[.6 .6 .6 .7]);
        plot(linspace(-pre_s,post_s,size(segs,1)), mean(segs,2), 'r','LineWidth',2);
        title(sprintf('Bin %d (n=%d)',b,size(segs,2))); xlabel('Time (s)'); ylabel('ΔF/F (%)');
    end
    savefig(fullfile(scriptDir,['BinTracesOv_' filename '.fig']));
    print('-dpdf', fullfile(scriptDir,['BinTracesOv_' filename '.pdf']));
    close(figC);
end

% Save result matrices
writematrix(peak_matrix,           'AllData_PeakFrequencyMatrix.csv');
writematrix(peak_amplitude_matrix, 'AllData_PeakAmplitudeMatrix.csv');

disp('Analysis complete: matrices and vector-friendly plots saved.');
