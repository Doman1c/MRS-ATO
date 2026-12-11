function phase4c_export_unregistered(manifestPath, output)
%PHASE4C_EXPORT_UNREGISTERED Read verified TWIX slices to the OspreyLoad boundary.
cases=jsondecode(fileread(manifestPath));
if ~isfolder(output), mkdir(output); end
for k=1:numel(cases)
    row=cases(k);
    directory=fullfile(output,row.subject,row.window);
    assert(~isfolder(directory),'Use a new export directory.');
    mkdir(directory);
    start=tic;
    saved=struct('subject',row.subject,'window',row.window,'na',row.na,'offset',row.offset,'status','adapter_failure');
    try
        selected=jsondecode(fileread(row.selection));
        assert(strcmp(sha256(selected.destination),selected.output_sha256),'Historical TWIX slice SHA-256 differs.');
        assert(strcmp(sha256(row.water),row.water_sha256),'Matched water SHA-256 differs.');
        job=fullfile(directory,'job.m');
        q=@(text) strrep(char(text),'''','''''');
        contents=sprintf(['seqType=''MEGA''; editTarget={''GABA''}; dataScenario=''invivo'';\n' ...
            'opts.SpecReg=''RobSpecReg''; opts.fit.method=''Osprey''; opts.fit.style=''Separate''; opts.saveNII=0;\n' ...
            'opts.fit.basisSetFile=''%s''; files={''%s''}; files_ref={''%s''}; outputFolder=''%s'';\n'], ...
            q(row.basis),q(selected.destination),q(row.water),q(directory));
        write(job,contents);
        saved.sha256_slice=selected.output_sha256;
        saved.sha256_water=row.water_sha256;
        addpath(genpath(row.osprey),'-begin');
        entry=which('OspreyLoad');
        assert(startsWith(lower(entry),lower([row.osprey filesep])),'Unexpected Osprey installation.');
        c=OspreyJob(job,0);
        assert(~c.flags.speedUp && ~c.flags.didLoad && ~c.flags.didProcess && ~c.flags.didFit);
        c=OspreyLoad(c);
        assert(c.flags.didLoad && ~c.flags.didProcess && ~c.flags.didFit && c.flags.hasRef && c.flags.coilsCombined);
        raw=c.raw{1}; ref=c.raw_ref{1};
        assert(strcmp(c.vendor,'Siemens') && strcmp(c.datatype,'TWIX'));
        assert(raw.dims.t==1 && raw.dims.averages==2 && raw.dims.subSpecs==3 && raw.dims.coils==0);
        assert(isequal(size(raw.fids),[4096 row.na/2 2]) && ~raw.flags.averaged && ~isfield(raw,'specReg'));
        assert(raw.averages==row.na && raw.rawAverages==row.na && raw.te==68 && raw.tr==2000);
        assert(raw.dwelltime==0.00025 && raw.txfrq==ref.txfrq && raw.dwelltime==ref.dwelltime && ref.dims.coils==0);
        assert(all(isfinite(ref.fids(:))) && any(abs(ref.fids(:))>0));
        fids=raw.fids;
        spectra_probe=raw.specs(:,[1 end],:);
        time=raw.t; ppm=raw.ppm;
        dwell_s=raw.dwelltime; tx_hz=raw.txfrq; fida_hz_per_ppm=raw.Bo*42.577; center_ppm=raw.centerFreq;
        water_fids=ref.fids;
        save(fullfile(directory,'input.mat'),'fids','spectra_probe','time','ppm','dwell_s','tx_hz','fida_hz_per_ppm','center_ppm','water_fids','-v7');
        saved.status='unregistered_coil_combined'; saved.averaging=false; saved.registration=false;
        saved.shape=size(fids); saved.dtype=class(fids); saved.tx_hz=tx_hz; saved.dwell_s=dwell_s;
        saved.native_sum_scale=1; saved.water_shape=size(water_fids);
        if isfield(c,'coilcomb') && isfield(c.coilcomb,'ref'), saved.coil_source=c.coilcomb.ref; end
    catch failure
        saved.error=getReport(failure,'extended','hyperlinks','off');
    end
    saved.seconds=toc(start);
    write(fullfile(directory,'input_outcome.json'),jsonencode(saved,'PrettyPrint',true));
    fprintf('%s %s %s (%.2fs)\n',row.subject,row.window,saved.status,saved.seconds);
end
end

function write(path,contents)
id=fopen(path,'w','n','UTF-8'); assert(id>=0);
closeFile=onCleanup(@() fclose(id)); %#ok<NASGU>
fprintf(id,'%s\n',contents);
end

function value=sha256(path)
digest=java.security.MessageDigest.getInstance('SHA-256');
fid=fopen(path,'rb'); assert(fid>=0);
cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
while ~feof(fid)
    bytes=fread(fid,1024*1024,'*uint8');
    [message,code]=ferror(fid);
    assert(code==0 || feof(fid),message);
    digest.update(typecast(bytes,'int8'));
end
value=lower(reshape(dec2hex(typecast(digest.digest(),'uint8'),2).',1,[]));
end
