function [microparams_grp]=extract_microstates(opt,corr_tw,ind_tw,cmat_allstr,n_subs)

% Inputs:
%   corr_tw     : correlation values between spatial maps of each subject and at each temporal window with each of the significant maps states of both groups (output of do_backfitting.m)
%   ind_tw      : the index of significant state with the maximum correlation value (for each subject and at each temporal window) (output of do_backfitting.m)
%   cmat_allstr : output cell of length (n_subs) containing loaded cmat results for each subject

%   n_subs      : number of subjects
%   opt         : structure containing the following field:
%                 opt.cCAT      : number of significant kept states
%                 opt.ind_0s    : onset time (index of the first window; 1 at rest)
%                 opt.deltat    : difference time between two time windows (in sec), scalar or one per subject
%                 opt.pieces    : (optional) cell, per subject: continuous piece of each window
%                 opt.state_maps: (optional) nROI x nROI x cCAT maps; GEV then uses
%                                 the clustering's similarity (as IndGEV)
%                 opt.method    : (optional) clustering_method of the states (default modkmeans)
%
% Output:
%   microparams_grp : output structure of microstats parameters relative to the group, with the following fields:
%                     microparams_grp.fraction_covtime : fraction of time a given state is active
%                     microparams_grp.freq_occurence   : average number of times per second a state is dominant
%                     microparams_grp.avg_lifespan     : average duration of a given state
%                     microparams_grp.GEV              : global explained variance of a given state
%                     microparams_grp.TR               : transition probabilities between states
%                     microparams_grp.TRsym0           : transition probabilities between states (symmetric version with diagonal = 0)
%
% Kept besides extract_microfeatures for its window-to-window transition
% matrices and its own definitions, which count the segments cut by the
% edges of the recording. Details:
% - the occurrence rate is per second of each subject's own recording;
% - GEV is the share of the spatial variance (GFP^2, edges of the lower
%   triangle) of all the subject's windows that the state explains in its
%   own windows: the sum over the state's windows of (GFP x similarity)^2
%   over the sum of GFP^2 over all windows, with the clustering's
%   similarity with the state maps (opt.state_maps, explained_variance), as
%   IndGEV of extract_microfeatures (the states' GEVs add up to the subject's total);
% - a state never visited has a lifespan of NaN (0 would pull group
%   means down) and explains 0 of the variance; its transition row is NaN;
% - recordings with cuts: segments end at a cut and no transition is
%   counted across it.

if ~isfield(opt, 'ind_0s'), opt.ind_0s = 1; end
for istate=1:opt.cCAT
    fraction_covtime{istate} = zeros(n_subs, 1); %#ok<AGROW>
    freq_occurence{istate} = zeros(n_subs, 1); %#ok<AGROW>
    avg_lifespan{istate} = nan(n_subs, 1); %#ok<AGROW>
    GEV{istate} = zeros(n_subs, 1); %#ok<AGROW>
end
TR = cell(1, n_subs); TRsym0 = cell(1, n_subs);
for isub=1:n_subs
    vector=ind_tw{isub}(opt.ind_0s:end);
    vector = vector(:)';
    pc = ones(size(vector));
    if isfield(opt, 'pieces') && numel(opt.pieces) >= isub, pc = opt.pieces{isub}(opt.ind_0s:end); pc = pc(:)'; end
    dt = opt.deltat(min(isub, numel(opt.deltat)));
    totaltime = numel(vector) * dt;
    % segments (runs of one state within one piece)
    change = [true, diff(vector) ~= 0 | diff(pc) ~= 0];
    starts = find(change);
    lens = diff([starts, numel(vector) + 1]);
    seg_state = vector(starts);
    % spatial variance of every window (edges of the lower triangle)
    cmat = cmat_allstr{isub};
    nROI = size(cmat,1);
    low = tril(true(nROI), -1);
    net = reshape(cmat(:,:,opt.ind_0s:end), nROI*nROI, []);
    if isfield(opt, 'state_maps')                % the clustering's similarity
        method = clustering_method('modkmeans');
        if isfield(opt, 'method'), method = opt.method; end
        maps = reshape(opt.state_maps, nROI * nROI, []);
        gev = explained_variance(maps(low(:), 1:opt.cCAT), net(low(:), :), vector, method);
    else                                         % the backfitting's similarity
        gfp = std(double(net(low(:), :)), 1, 1);
    end
    for istate=1:opt.cCAT
        in = vector == istate;
        if ~any(in), continue; end
        %calcul fraction coverage time
        fraction_covtime{istate}(isub,1) = nnz(in)/numel(vector);
        %calcul freq occurence
        freq_occurence{istate}(isub,1) = nnz(seg_state == istate)/totaltime;
        %calcul avg lifespan
        avg_lifespan{istate}(isub,1) = mean(lens(seg_state == istate))*dt;
        %calcul GEV (Global Explained Variance)
        if isfield(opt, 'state_maps')
            GEV{istate}(isub,1) = gev(istate);
        else
            vector_corr = corr_tw{isub}(istate, opt.ind_0s:end);
            GEV{istate}(isub,1) = sum((gfp(in) .* vector_corr(in)).^2) / sum(gfp.^2);
        end
    end

    %calcul TransitionProba between states (window to window, within pieces)
    TR_i=zeros(opt.cCAT);
    for ii=1:length(vector)-1
        if pc(ii) ~= pc(ii+1), continue; end
        st1=vector(ii);st2=vector(ii+1);
        TR_i(st1,st2)=TR_i(st1,st2)+1;
    end
    TR{isub} = TR_i ./ sum(TR_i,2);                  % NaN for a state never left (never visited)
    %TR symmetric with diag=0: TRsym0
    TRsym0_i=(TR_i+TR_i')-diag(diag(TR_i+TR_i'));
    TRsym0{isub} = TRsym0_i ./ sum(TRsym0_i,2);
end

microparams_grp.fraction_covtime=fraction_covtime;
microparams_grp.freq_occurence=freq_occurence;
microparams_grp.avg_lifespan=avg_lifespan;
microparams_grp.GEV=GEV;
microparams_grp.TR=TR;
microparams_grp.TRsym0=TRsym0;

end
