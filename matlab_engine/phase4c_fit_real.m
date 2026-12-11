function phase4c_fit_real(project, manifestPath, averagesRoot, output)
%PHASE4C_FIT_REAL Common postprocessing and the frozen fixedGauss fit backend.
jobs=jsondecode(fileread(manifestPath));
methods={'B3-new','A1','A3'};
fixed=fullfile(project,'results','gate0','lcmodel_validation','fixedGauss');
backend=jsondecode(fileread(fullfile(project,'configs','phase2_frozen_backend.json')));
for type={'A','diff1'}
    name=type{1};
    assert(strcmp(hash_file(fullfile(fixed,['3T_megapress_Siemens_68ms_noMM_' name '.BASIS'])),backend.basis.(name)));
    assert(strcmp(hash_file(control_template(fixed,name)),backend.control.(name)));
end
addpath(genpath(jobs(1).osprey),'-begin');
for k=1:numel(jobs)
    row=jobs(k);
    target=fullfile(output,row.subject,row.window);
    assert(~isfolder(target),'Use a new fit-output folder.');
    mkdir(target);
    start=tic;
    record=struct('subject',row.subject,'window',row.window,'na',row.na,'offset',row.offset,'status','postprocess_failure');
    try
        parent=fullfile(averagesRoot,row.subject,row.window);
        assert(strcmp(jsondecode(fileread(fullfile(parent,'prepared.json'))).status,'prepared'));
        x=load(fullfile(parent,'averages.mat'));
        [corrected,phase,shift,water]=common_postprocess(x);
        record.common_phase_rad=phase; record.common_frequency_shift_hz=shift;
        record.water_ecc_reference_fid_norm=water;
        record.postprocess_seconds=toc(start);
        results=cell(1,numel(methods));
        ppm=x.ppm(:);
        spectra=complex(zeros(4096,3,3));
        previous=load(fullfile(row.previous_window,'window_spectra.mat'),'off','diff');
        for m=1:numel(methods)
            t=tic;
            folder=fullfile(target,methods{m}); mkdir(folder);
            off=corrected(:,1,m); on=corrected(:,2,m); diff=on-off;
            stack=complex([off on diff off+on]);
            raw=fida(stack,x);
            spectra(:,:,m)=raw.specs(:,1:3);
            cr=ppm>=2.94 & ppm<=3.12; subset=ppm(cr);
            [~,peakIndex]=max(real(raw.specs(cr,1)));
            naa=ppm>=1.94 & ppm<=2.08; edit=real(raw.specs(naa,3));
            data=struct('method',methods{m},'off_cr_peak_ppm',subset(peakIndex), ...
                'naa_negative_dominant',abs(min(edit))>max(edit),'off_fid_norm',norm(off),'diff_fid_norm',norm(diff), ...
                'off_spectral_norm_over_archived_b0',norm(raw.specs(:,1))/norm(previous.off), ...
                'diff_spectral_norm_over_archived_b0',norm(raw.specs(:,3))/norm(previous.diff));
            try
                [~,snr]=op_get_Multispectra_SNR(raw);
                lw=op_get_Multispectra_LW(raw);
                data.off_snr=snr{1}; data.diff_snr=snr{3};
                data.off_fwhm_hz=lw(1); data.diff_fwhm_hz=lw(3);
            catch failure
                data.metric_error=failure.message;
            end
            data.lcmodel_OFF=fit_one(project,fixed,row,folder,'A','OFF',off,x.tx_hz);
            data.lcmodel_DIFF=fit_one(project,fixed,row,folder,'diff1','DIFF',diff,x.tx_hz);
            data.status='success';
            if ~strcmp(data.lcmodel_OFF.status,'success') || ~strcmp(data.lcmodel_DIFF.status,'success'), data.status='fit_failure'; end
            data.method_seconds=toc(t);
            results{m}=data;
        end
        save(fullfile(target,'processed_spectra.mat'),'spectra','ppm','-v7');
        record.methods=results; record.status='processed';
    catch failure
        record.error=getReport(failure,'extended','hyperlinks','off');
    end
    record.total_seconds=toc(start);
    write(fullfile(target,'fit_outcome.json'),jsonencode(record,'PrettyPrint',true));
    fprintf('%s %s %s %.2fs\n',row.subject,row.window,record.status,record.total_seconds);
end
end

function [values,phase,shift,waterNorm]=common_postprocess(x)
water=fida(x.water,x,true);
[~,processed]=op_eccKlose(fida(x.fids(:,1,1),x),water);
phaseWater=processed.phase_ecc(:);
assert(numel(phaseWater)==4096 && all(isfinite(phaseWater)));
waterNorm=norm(processed.fids(:));
values=x.fids.*exp(-1i*phaseWater);
% Learn the same residual-water subtraction from equal OFF and ON once.
for state=1:2
    equal=fida(values(:,state,1),x);
    filtered=op_iterativeWaterFilter(equal,[4.2 4.9],32,3072,0);
    assert(all(isfinite(filtered.fids)),'Water filter returned nonfinite values.');
    values(:,state,:)=values(:,state,:)-(equal.fids-filtered.fids);
end
ref=fida(values(:,1,1)+values(:,2,1),x);
[shift,~]=osp_XReferencing(ref,[3.03 3.22],[1 1],[1.85 4.2]);
if abs(shift)>10, [shift,~]=osp_XReferencing(ref,2.01,1,[1.85 4.2]); end
ref=op_freqshift(fida(values(:,1,1),x),-shift);
[~,phase]=op_phaseCrCho(ref,1);
assert(isfinite(shift) && isfinite(phase));
values=values.*exp(2i*pi*shift*x.time(:)-1i*phase);
end

function raw=fida(values,x,isWater)
if nargin<3, isWater=false; end
raw=struct('fids',values,'specs',fftshift(fft(values,[],1),1),'sz',size(values), ...
    'ppm',x.ppm(:).','t',x.time(:).','dwelltime',x.dwell_s,'spectralwidth',1/x.dwell_s, ...
    'txfrq',x.tx_hz,'Bo',x.hz_per_ppm/42.577,'centerFreq',x.center_ppm,'te',68,'tr',2000,'seq','MEGAPRESS', ...
    'averages',1,'rawAverages',1,'subspecs',1,'rawSubspecs',1,'n',4096,'target',{{'GABA'}}, ...
    'dims',struct('t',1,'coils',0,'averages',0,'subSpecs',0,'extras',0), ...
    'flags',struct('averaged',true,'addedrcvrs',true,'writtentostruct',true,'zeropadded',false,'isUnEdited',false, ...
                   'isMEGA',true,'isHERMES',false,'isHERCULES',false,'isISIS',false,'isFourSteps',false, ...
                   'subtracted',false,'freqcorrected',false));
if isWater
    raw.dims.averages=2; raw.flags.averaged=false; raw.averages=size(values,2); raw.rawAverages=raw.averages;
elseif size(values,2)==4
    raw.dims.subSpecs=2; raw.subspecs=4; raw.rawSubspecs=2; raw.names={'A','B','diff1','sum'};
end
end

function result=fit_one(project,fixed,caseInfo,folder,edit,spectrumName,fid,transmitter)
result=struct('status','fit_failure'); start=tic;
try
    dest=fullfile(folder,spectrumName);
    previousRaw=fullfile(caseInfo.previous_window,[spectrumName '.RAW']);
    expected=regexp(fileread(previousRaw),'(?s)^(.+?\$NMID.*?\$END)\s*[\r\n]','tokens','once');
    assert(isscalar(expected),'Historical RAW header could not be verified.');
    rawPath=[dest '.RAW'];
    write(rawPath,sprintf('%s\n%s',expected{1},sprintf('  % 7.6e  % 7.6e\n',[real(fid) -imag(fid)].')));
    content=splitlines(string(fileread(rawPath)));
    delimiter=find(strtrim(content)=="$END",1,'last');
    numbers=sscanf(strjoin(content(delimiter+1:end),newline),'%f');
    reread=complex(numbers(1:2:end),numbers(2:2:end));
    result.raw_serialization_relative_l2=norm(reread-conj(fid))/norm(fid);
    assert(result.raw_serialization_relative_l2<5e-7);
    control=fileread(control_template(fixed,edit));
    selection=jsondecode(fileread(caseInfo.selection));
    control=field(control,'srcraw',['''' linux_path(selection.source) '''']);
    control=field(control,'hzpppm',sprintf('%.6e',transmitter/1e6));
    suffix={'filraw','.RAW';'filps','.ps';'filtab','.table';'filcsv','.csv';'filcoo','.coord';'filpri','.print'};
    for i=1:size(suffix,1), control=field(control,suffix{i,1},['''' linux_path([dest suffix{i,2}]) '''']); end
    assert(~isempty(regexpi(control,'(?m)^\s*dows\s*=\s*F','once')));
    controlPath=[dest '.control']; write(controlPath,control);
    cmd=sprintf('wsl -d Ubuntu -- bash %s %s %s',linux_path(fullfile(project,'scripts','run_s01_pilot_lcmodel.sh')),linux_path(controlPath),linux_path(dest));
    [exitcode,log]=system(cmd);
    write([dest '.run.log'],sprintf('Exit: %d\n%s',exitcode,log));
    assert(exitcode==0 && isfile([dest '.table']) && isfile([dest '.coord']),'Pinned LCModel fit did not complete.');
    table=mrs_readLcmodelTABLE([dest '.table']);
    [model,~,~,~]=mrs_readLcmodelCOORD([dest '.coord']);
    finite=all(isfinite(model(:,1:2)),2);
    baseline=zeros(size(model,1),1); if size(model,2)>=3, baseline=model(:,3); end
    result.normalized_residual=norm(model(finite,1)-model(finite,2))/norm(model(finite,1)-baseline(finite));
    result.snr=str2double(string(table.snr)); result.fwhm_ppm=str2double(string(table.fwhm));
    if strcmp(spectrumName,'OFF'), targets={'tCr','Cr+PCr';'tNAA','NAA+NAAG'};
    else, targets={'GABAplus','GABA+MM30';'Glx','Glu+Gln'}; end
    for i=1:2
        idx=find(strcmp(table.name,targets{i,2}));
        item=struct('native_label',targets{i,2},'estimate',NaN,'native_pct_sd',NaN,'status','missing_native_row');
        if isscalar(idx)
            item.estimate=table.concentration(idx); item.native_pct_sd=table.SDpct(idx); item.status='reported';
            if item.native_pct_sd>20, item.status='reported_high_uncertainty'; end
            if item.estimate==0 || item.native_pct_sd==999, item.status='zero_amplitude_or_999_pctSD'; end
        end
        result.(targets{i,1})=item;
    end
    result.status='success';
catch failure
    result.error=getReport(failure,'extended','hyperlinks','off');
end
result.seconds=toc(start);
end

function changed=field(text,name,value)
pattern=['(?mi)^[ \t]*' name '[ \t]*=[^\r\n]*'];
assert(numel(regexp(text,pattern,'start'))==1,'Frozen CONTROL field must be unique.');
changed=regexprep(text,pattern,[' ' name ' = ' value]);
end

function name=control_template(directory,edit)
name=fullfile(directory,'LCModelControlFiles',['lcmodel_validation_fixedGauss_' edit '.wsl.control']);
end

function out=linux_path(path)
parts=regexp(path,'^([A-Za-z]):[\\/]([A-Za-z0-9_.\\/\-]+)$','tokens','once');
assert(~isempty(parts),'Use a drive-mounted project path without shell metacharacters.');
out=['/mnt/' lower(parts{1}) '/' strrep(parts{2},'\','/')];
end

function write(path,data)
f=fopen(path,'w','n','UTF-8'); assert(f>=0);
closer=onCleanup(@() fclose(f)); %#ok<NASGU>
fprintf(f,'%s\n',data);
end

function h=hash_file(path)
digest=java.security.MessageDigest.getInstance('SHA-256');
f=fopen(path,'rb'); assert(f>=0); closer=onCleanup(@() fclose(f)); %#ok<NASGU>
while ~feof(f), digest.update(typecast(fread(f,1024*1024,'*uint8'),'int8')); end
h=lower(reshape(dec2hex(typecast(digest.digest(),'uint8'),2).',1,[]));
end
