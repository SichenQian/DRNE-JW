% RUN_DRTSPD_SIMULATIONS  Reproduce Tables 1-2 and Figures 1-3 of the paper.
% Inputs: market_data_processed.csv, or the versioned OPSD hourly table.
% Outputs: drtspd_results.mat, figures/, Table 2 in LaTeX and a verification report.
% The default runs all experiments. DRTSPD_MODE=redraw reads the archived results.
clearvars
rng(20261124, 'twister');
root = fileparts(mfilename('fullpath'));
started = tic;
archive = fullfile(root,'market_data_processed.csv');
mode=lower(strtrim(getenv('DRTSPD_MODE')));
assert(any(strcmp(mode,{'','full','redraw'})),'DRTSPD_MODE must be full or redraw.');
redraw=strcmp(mode,'redraw'); resultFile=fullfile(root,'drtspd_results.mat');
cached=struct(); raw='';
if isfile(resultFile)
    saved=load(resultFile,'provenance');
    if isfield(saved,'provenance'), cached=saved.provenance; end
end
if redraw, assert(isfile(resultFile) && isfield(cached,'archiveSHA256'),'Redraw requires drtspd_results.mat.'); end
needSource=~isfield(cached,'rawAudit') || ~isfile(archive) || ~strcmp(fileHash(archive),cached.archiveSHA256) || ~isempty(getenv('DRTSPD_OPSD_RAW'));
if needSource, [raw,rawCleanup]=officialRaw(root); end
[data, provenance]=marketArchive(archive,raw);
if redraw
    assert(strcmp(provenance.archiveSHA256,cached.archiveSHA256) && strcmp(provenance.rawSHA256,cached.rawSHA256),...
        'Processed CSV or raw-source identity differs from the saved numerical experiment.');
end
regions = {'DE','AT','FR','BE','NL'};
split = height(data)-20000;
obs = data{:,strcat('xi_',regions)};
pool = obs(1:split,:);
holdout = obs(split+1:end,:);
if redraw
    load(resultFile,'regions','cfg','p','K','supportWidth','baseIndex','samples','theory','xReg','base','xDR','orig','cert','gap','referenceGap','foundation','dynamics','scaling','sensitivity','models','mc','timing','selfcheck');
    assert(all(selfcheck.pass),'Stored numerical checks include a failure.');
else
    cfg = parameters(data,regions);
    K = [20 50 120 300 800];
    supportWidth = cfg.U-cfg.L;
    assert(all(obs>=cfg.L & obs<=cfg.U,'all'));
    epsilon = cfg.operatingEps;
    p = settings(cfg,epsilon,cfg.rho,cfg.nu);
    [samples,baseIndex] = drawSample(pool,K);
    theory = gains(p);
    fprintf('F modulus %.5g, alpha %.5g, beta %.5g, tau %.5g\n',theory.muF,theory.alpha,theory.beta,theory.tau);
    assert(theory.muF>0 && theory.c2>0,'Certified design failed.');
    [xReg,base] = equilibrium(p,samples,'regular');
    [xDR,orig] = equilibrium(p,samples,'joint');
    cert = certificates(p,base);
    gap = robustGap(p,samples,xReg);
    referenceGap = robustGap(p,samples,xDR);
    foundation = auditFoundation(p,samples,xReg,base);
    assert(all(cert.lower(:)>0) && all(cert.upper(:)>0),'A baseline multiplier meets a box face.');
    fprintf('Baseline gap %.8g, saddle floor margin %.6g\n',max(gap.point),min(cert.lower,[],'all'));
    timeBase = toc(started);
    fprintf('Integrating the full heterogeneous projected dynamics ...\n');
    clockODE=tic;
    dynamics = dynamicsStudy(p,theory,samples,xReg,base,pool);
    timeODE=toc(clockODE);
    fprintf('ODE study %.2f s. Evaluating certificates and competing games ...\n',timeODE);
    clockSweeps=tic;
    scaling = scalingStudy(p,theory,pool);
    sensitivity = certificateStudy(p,samples,dynamics,xReg,theory,cert,pool,holdout);
    models = ambiguityStudy(p,samples,xReg,base);
    timeSweeps=toc(clockSweeps);
    fprintf('Running repeated real-market sample and holdout comparisons ...\n');
    clockMC=tic;
    mc = statisticalStudy(p,pool,holdout,supportWidth);
    timeMC=toc(clockMC);
    timing=struct('baseline',timeBase,'heterogeneousODE',timeODE,'scalingAndSweeps',timeSweeps,'monteCarlo',timeMC);

end
if needSource
    provenance.rawAudit=sourceAudit(raw,data,p);
else
    provenance.rawAudit=cached.rawAudit;
end
if needSource, clear rawCleanup; end
selfcheck = verifyResults(p,theory,xReg,base,cert,gap,referenceGap,foundation,dynamics,scaling,sensitivity,models,mc,orig);
alignment=assumptionAudit(data,p,theory,samples,baseIndex,mc);
clockFigures=tic;
makeFigures(root,p,theory,xReg,xDR,dynamics,scaling,sensitivity,models,mc);
[bidShift,costShift]=ambiguityTable(root,models,regions);
if ~redraw
    timing.figures=toc(clockFigures); timing.totalBeforeArchive=toc(started);
    save(resultFile,'provenance','regions','cfg','p','K','supportWidth','baseIndex','samples','theory','xReg','base','xDR','orig','cert','gap','referenceGap','foundation','dynamics','scaling','sensitivity','models','mc','timing','selfcheck','-v7.3');
end
anchors=manuscriptAnchors(p,theory,K,xReg,xDR,cert,gap,scaling,sensitivity,models,mc,bidShift,costShift,provenance.rawAudit);
writeReport(root,p,theory,provenance,alignment,selfcheck,anchors,mc);
fprintf('Verified %d numerical checks and %d manuscript values.\n',height(selfcheck),height(anchors));
fprintf('Completed in %.2f s. Output directory %s\n',toc(started),root);

function [T,info]=marketArchive(path,raw)
% Build or read the five-region OPSD archive and record its source hashes.
info.url='https://data.open-power-system-data.org/time_series/2020-10-06/time_series_60min_singleindex.csv';
info.doi='https://doi.org/10.25832/time_series/2020-10-06';
info.rawSHA256='6a7f2bc571314cbf9c321cc03437691cd4be95c3a6f075e60ff99e8035c704c8';
cs={'DE','AT','FR','BE','NL'}; caps=[80000 13000 100000 15000 24000];
if ~isempty(raw), assert(strcmpi(fileHash(raw),info.rawSHA256),'Raw OPSD checksum mismatch.'); end
if ~isfile(path)
    opts=detectImportOptions(raw,'VariableNamingRule','preserve');
    wind=strcat(cs,'_wind_generation_actual'); wind{2}='AT_wind_onshore_generation_actual'; wind{3}='FR_wind_onshore_generation_actual';
    forecast=strcat(cs,'_load_forecast_entsoe_transparency'); sol=strcat(cs,'_solar_generation_actual');
    loadNames=strcat(cs,'_load_actual_entsoe_transparency');
    opts.SelectedVariableNames=[{'utc_timestamp'},forecast,sol,wind,loadNames];
    opts=setvartype(opts,'utc_timestamp','string');
    R=readtable(raw,opts);
    stamp=string(R.utc_timestamp); F=R{:,forecast};
    valid=all(isfinite(F)&F>0,2) & stamp>="2015-01-01T00:00:00Z";
    stamp=stamp(valid); F=F(valid,:); W=R{valid,wind}; S=R{valid,sol}; D=R{valid,loadNames};
    hr=str2double(extractBetween(stamp,12,13)); train=(1:numel(stamp))'<=numel(stamp)-20000;
    T=table(stamp,'VariableNames',{'utc_timestamp'});
    for i=1:5
        keep=train & isfinite(W(:,i)) & isfinite(S(:,i)) & W(:,i)>=0 & S(:,i)>=0;
        G=W(:,i)+S(:,i);
        climatology=accumarray(1+hr(keep),G(keep),[24 1],@mean); % training hours only
        ok=keep & D(:,i)>0 & isfinite(D(:,i));
        s90=quantile(G(ok)./D(ok,i),.90);
        T.(['load_MW_',cs{i}])=F(:,i);
        T.(['renew_clim_MW_',cs{i}])=climatology(1+hr);
        T.(['xi_',cs{i}])=.62+.88*(F(:,i)-climatology(1+hr))/caps(i);
        T.(['wind_solar_share_p90_',cs{i}])=repmat(s90,height(T),1);
    end
    writetable(T,path);
end
opts=detectImportOptions(path); opts=setvartype(opts,'utc_timestamp','string'); T=readtable(path,opts);
info.archiveSHA256=fileHash(path);
assert(height(T)>=50000 && numel(unique(T.utc_timestamp))==height(T) && issorted(T.utc_timestamp));
end

function h=fileHash(path)
% Return the SHA-256 digest of a file without loading it into memory.
md=java.security.MessageDigest.getInstance('SHA-256');
fid=fopen(path,'rb'); closeFile=onCleanup(@() fclose(fid));
while ~feof(fid), md.update(fread(fid,1048576,'*uint8')); end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end

function c=parameters(T,cs)
% Set the market, communication graph and archive-based pre-sampling anchors.
c.regions=cs; c.L=[.46 .60 .61 .69 .50]; c.U=[1.40 1.42 1.50 1.42 1.43];
c.xlo=.30; c.xhi=.65;
c.a=[2.0 2.1 2.0 2.1 2.0]; c.price=[.92 1.00 .96 1.04 .94];
c.r=.08*ones(1,5); c.c=.12*ones(1,5); c.e=.50*ones(1,5); c.h=.018*ones(1,5);
c.j=[2 1 4 5 3]; c.kj=[3 4 1 2 1]; c.jj=[c.j(:),c.kj(:)];
c.A=[0 0 1 1 1;0 0 1 1 1;1 1 0 0 0;1 1 0 0 0;1 1 0 0 0]; c.lap=diag(sum(c.A,2))-c.A;
c.rho=.09*ones(1,5); c.pActive=.8; c.shift=c.rho/(1.05*sqrt(c.pActive));
c.operatingEps=.16*ones(1,5); c.nu=.65; c.muz=.65;
c.floorX=.92*ones(1,5); c.floorY=.36*ones(1,5);
c.threshold=median(T{1:height(T)-20000,strcat('xi_',cs)},1);
% Historical mean demand and posted-price dispatch specify the anchor before sampling.
offer=c.price./c.a; c.meanLoad=mean(T{1:height(T)-20000,strcat('xi_',cs)},1);
loadStress=c.meanLoad-c.operatingEps;
base=c.c.*offer; scarcityCharge=c.h.*loadStress.^2;
g1=base-scarcityCharge; g2=base+scarcityCharge; vs=hypot(g1,g2);
flow=offer(c.kj)-offer(c.j)+c.rho.*(g2-g1)./vs;
c.posted=[(c.e+c.r.*offer-2*c.h.*loadStress.*flow)./(2*c.operatingEps);vs./(2*c.rho)];
end

function p=settings(c,epsi,rho,nu)
% Form the dual boxes and analytic derivative bounds for the given budgets.
p=c; p.eps=epsi+zeros(1,5); p.rho=rho+zeros(1,5); p.nu=nu+zeros(1,5);
p.dopp=2*(p.xhi-p.xlo);
p.Lzz=2*p.h*(p.xhi-p.xlo); p.Lzy=2*sqrt(2)*p.h.*p.U; p.Lxz=p.r; p.Lxy=sqrt(2)*p.c;
for i=1:5
    [xx,zz,v1,v2]=ndgrid([p.xlo p.xhi],[p.L(i) p.U(i)],[p.xlo p.xhi],[p.xlo p.xhi]);
    [gx,gz,gy]=derivatives(p,i,xx(:),zz(:),[v1(:),v2(:)]);
    p.Bx(i)=max(abs(gx)); p.lz(i)=max(abs(gz)); p.ly(i)=max(vecnorm(gy,2,2));
    p.lJ(i)=norm([p.a(i) p.Lxz(i) p.Lxy(i);p.Lxz(i) p.Lzz(i) p.Lzy(i);p.Lxy(i) p.Lzy(i) 0],2);
end
p.lphi=hypot(p.Bx,p.ly); p.lo=[p.floorX;p.floorY]; p.anchor=p.posted;
p.untruncated=[p.lz./(2*p.eps);p.ly./(2*p.rho)]; p.hi=max(p.untruncated,1.25*p.anchor);
assert(all(p.anchor>p.lo,'all') && all(p.anchor<=p.hi,'all'));
end

function [gx,gz,gy]=derivatives(p,i,x,z,V)
% Evaluate the own-offer, demand and rival gradients for all sample atoms.
% Rival columns correspond to the two-hop region and the one-hop region.
gx=p.a(i)*x-p.price(i)-p.r(i)*z+p.c(i)*(V(:,1)+V(:,2));
gz=-p.e(i)-p.r(i)*x+2*p.h(i)*z.*(V(:,2)-V(:,1));
gy=[p.c(i)*x-p.h(i)*z.^2,p.c(i)*x+p.h(i)*z.^2];
end

function [muF,cross]=monotonicity(p)
% Compute the uniform monotonicity bound and cross terms of Proposition 24.
muq=min(p.nu,p.muz); muxi=min(p.nu,2*p.lo(1,:)-p.Lzz);
dbar=min(p.dopp,p.ly./(2*p.lo(2,:))); lv=2*hypot(p.hi(2,:),dbar)./muq;
cross=(p.Lxy+p.Lxz.*p.Lzy./muxi).*lv;
muF=min(p.a)-2*max(cross);
end

function t=gains(p)
% Compute the admissible gains and decay constants in Theorem 18.
muq=min(p.nu,p.muz); [t.muF,t.cross]=monotonicity(p); t.muq=min(muq);
[V,D]=eig(p.lap); [ev,order]=sort(diag(D)); t.modes=V(:,order(2:end)); t.spectrum=ev;
t.lxq=sqrt(p.lJ.^2+4*p.hi(2,:).^2+4*p.dopp^2); t.lqq=max(p.nu,p.lJ+2*max(p.hi,[],1))+2*max(p.dopp,p.U-p.L);
t.lF=norm(p.lJ.*(1+t.lxq./muq)); t.lG=max(p.lJ); t.lh=max(t.lxq./muq); t.ltilde=t.lG*(1+t.lh);
t.gammaMin=(t.ltilde+(t.lF+t.ltilde)^2/(4*t.muF))/ev(2); t.gamma=1.50*t.gammaMin;
t.Q=[t.muF/5,-(t.lF+t.ltilde)/(2*sqrt(5));-(t.lF+t.ltilde)/(2*sqrt(5)),t.gamma*ev(2)-t.ltilde];
t.mug=smallEigen(t.Q); t.lg=t.ltilde+t.gamma*ev(end);
t.alphaMax=2*t.mug/t.lg^2; t.betaMax=2*t.muq/max(t.lqq)^2;
t.alpha=.5*t.alphaMax; t.beta=.5*t.betaMax;
% Rationalized 1-sqrt(1-d) retains the slow contraction in double precision.
dx=t.alpha*(2*t.mug-t.alpha*t.lg^2); dq=t.beta*(2*t.muq-t.beta*max(t.lqq)^2);
t.dx=dx/(1+sqrt(1-dx)); t.dq=dq/(1+sqrt(1-dq));
t.tauMax=t.dx*t.dq/(2*t.alpha*t.lh*t.lG); t.tau=.50*t.tauMax;
t.b=t.alpha*t.lG/(t.lh*(2-t.dx)); t.theta=[t.dx,-t.alpha*t.lG;-t.alpha*t.lG,t.b*(t.dq/t.tau-t.alpha*t.lh*t.lG)];
t.thetaMin=smallEigen(t.theta);
t.c2=t.thetaMin/max(1,t.b);
t.c1=sqrt(max(1,t.b)/min(1,t.b)*((1+t.lh)^2+1)*(1+t.lh^2));
for i=1:5
    t.M(:,:,i)=[2*p.lo(1,i)-p.Lzz(i)-p.muz,-p.Lzy(i);-p.Lzy(i),2*p.lo(2,i)-p.muz];
    t.mineigM(i)=min(eig(t.M(:,:,i)));
end
end

function v=smallEigen(A)
% Evaluate the smaller eigenvalue of a positive two-by-two matrix.
v=(A(1,1)*A(2,2)-A(1,2)^2)/((trace(A)+hypot(A(1,1)-A(2,2),2*A(1,2)))/2);
end

function [s,idx]=drawSample(pool,K)
% Draw each region's empirical distribution with replacement and retain indices.
s=cell(1,5); idx=s;
for i=1:5, idx{i}=randi(size(pool,1),K(i),1); s{i}=pool(idx{i},i); end
end

function y=clip(x,lo,hi)
% Project each coordinate onto its closed interval.
y=min(max(x,lo),hi);
end

function s=localSaddle(p,i,u,x,y,mode,warm)
% Solve one player's semi-dual and certify the unregularized value when applicable.
if nargin<7, warm=[]; end
rad=[p.eps(i);p.rho(i)]; reg=strcmp(mode,'regular'); fixed=strcmp(mode,'fixed');
prodGame=strcmp(mode,'product'); joint=strcmp(mode,'joint');
free=[reg||fixed||((joint||prodGame||strcmp(mode,'exogenous'))&&rad(1)>0);
      reg||fixed||((joint||prodGame||strcmp(mode,'strategic'))&&rad(2)>0)];
% A monotone exposure with a budget reaching the lower support is saturated.
pin=u; monotone=p.e(i)+p.r(i)*p.xlo>2*p.h(i)*p.U(i)*(p.xhi-p.xlo);
if ~reg && ~fixed && free(1) && monotone && norm(u-p.L(i))/sqrt(numel(u))<=rad(1)
    pin(:)=p.L(i); free(1)=false;
end
lo=zeros(2,1); hi=inf(2,1); nu=0;
if reg||fixed, lo=p.lo(:,i); hi=p.hi(:,i); nu=p.nu(i); end
lo(~free)=0; hi(~free)=0;
z0=clip(mean(u)-rad(1),p.L(i),p.U(i));
[~,gz,gy]=derivatives(p,i,x,z0,y);
l=[abs(gz)/(2*max(rad(1),.015));norm(gy)/(2*max(rad(2),.015))];
if reg, l=p.anchor(:,i); end
if ~isempty(warm), l=warm; end
if fixed, l=p.fixed(:,i); end
l=clip(l,lo,hi);
for it=1:85
    [z,V,S]=maxAtoms(p,i,u,x,y,l,free,pin,prodGame);
    dz=z-u; dv=V-y; used=[mean(dz.^2);mean(sum(dv.^2,2))];
    g=rad.^2-used+nu*(l-p.anchor(:,i));
    res=norm(l-clip(l-g,lo,hi),inf);
    if fixed || res<1.3e-12, break, end
    H=S+nu*eye(2); active=free & ~((l<=lo+1e-13 & g>=0) | (l>=hi-1e-13 & g<=0));
    step=zeros(2,1); step(active)=-pinv(H(active,active),1e-13)*g(active);
    if norm(step)==0, step(active)=-sign(g(active))*.04; end
    val=meanCost(p,i,x,z,V)+l'*(rad.^2-used)+.5*nu*sum((l-p.anchor(:,i)).^2);
    for ls=0:42
        n=clip(l+step*2^-ls,lo,hi);
        if any(n(free)<=0), continue, end
        [zz,vv]=maxAtoms(p,i,u,x,y,n,free,pin,prodGame);
        bb=[mean((zz-u).^2);mean(sum((vv-y).^2,2))]; newg=rad.^2-bb+nu*(n-p.anchor(:,i));
        nv=meanCost(p,i,x,zz,vv)+n'*(rad.^2-bb)+.5*nu*sum((n-p.anchor(:,i)).^2);
        if norm(n-clip(n-newg,lo,hi),inf)<.85*res || nv<=val+1e-4*(g'*(n-l))+4*eps(max(1,abs(val)))
            l=n; break
        end
    end
    assert(ls<42,'Dual search stalled (%d %s)',i,mode);
end
assert(it<85,'Dual iteration limit, i=%d, %s, l=%.5g %.5g, residual %.4g',i,mode,l(1),l(2),res);
s.z=z; s.v=V; s.l=l; s.r=sqrt(used); [gx,gz,gy]=derivatives(p,i,x,z,V);
s.grad=mean(gx); s.value=meanCost(p,i,x,z,V)+l'*(rad.^2-used)+.5*nu*sum((l-p.anchor(:,i)).^2);
s.its=it; s.kkt=res; s.fw=0; s.upper=s.value; s.primal=NaN; s.primalBR=NaN; s.pd=NaN;
if ~reg && ~fixed
    % A tangent bounds the full inner maximization when the Hessian is NSD.
    if all(free)
        assert((2*l(1)-p.Lzz(i))*2*l(2)>p.Lzy(i)^2,'Global inner certificate needs refinement, i=%d %s l=(%.6g %.6g)',i,mode,l);
    elseif free(1)
        assert(2*l(1)>p.Lzz(i),'Exogenous block lacks a global certificate.');
    end
    if free(1)
        hz=gz-2*l(1)*dz;
        s.fw=mean(max(hz.*(p.U(i)-z),hz.*(p.L(i)-z)));
    end
    if free(2)
        hv=gy-2*l(2)*dv;
        if prodGame, hv=mean(hv,1); end
        s.fw=s.fw+mean(sum(max(hv.*(p.xhi-V),hv.*(p.xlo-V)),2));
    end
    zz=u+dz*min(1,rad(1)/max(realmin,s.r(1)));
    vv=y+dv*min(1,rad(2)/max(realmin,s.r(2)));
    s.primal=meanCost(p,i,x,zz,vv);
    dd=derivatives(p,i,x,zz,vv);
    br=clip(x-mean(dd)/p.a(i),p.xlo,p.xhi);
    s.primalBR=meanCost(p,i,br,zz,vv);
    s.upper=s.value+s.fw; s.pd=max(0,s.upper-s.primal);
    assert(s.pd<1.5e-8,'Global primal-dual width i=%d %s: %.5g',i,mode,s.pd);
end
end

function [z,V,S]=maxAtoms(p,i,u,x,y,l,free,pin,product)
% Maximize atom payoffs and form the dual curvature for the selected ambiguity model.
% Both line-flow components respond to a common scarcity price. The scalar
% Newton steps below act on all atoms in parallel, including projected faces.
h=p.h(i); base=p.c(i)*x; exposure=p.e(i)+p.r(i)*x; signFlow=[-1 1];
den=max(realmin,2*l(2)); z=pin; V=y;
if all(free) && product
    m=mean(u.^2);
    for it=1:32
        V=clip(y+(base+h*m*signFlow)/den,p.xlo,p.xhi);
        flow=V(2)-V(1); z=conditionalZ(p,i,u,flow,h,exposure,l(1));
        target=mean(z.^2); if abs(target-m)<3e-14, break, end
        alive=sum(V>p.xlo & V<p.xhi)/den;
        slope=mean((z>p.L(i)&z<p.U(i)).*(2*h*z).^2)*alive/max(realmin,2*l(1)-2*h*flow);
        if slope<.99, m=clip(m+(target-m)/(1-slope),p.L(i)^2,p.U(i)^2); else, m=target; end
    end
elseif all(free)
    for it=1:28
        V=clip(y+(base+h*z.^2*signFlow)/den,p.xlo,p.xhi); flow=V(:,2)-V(:,1);
        curv=2*l(1)-2*h*flow-sum(V>p.xlo & V<p.xhi,2).*(2*h*z).^2/den;
        target=clip(z+(-exposure+2*h*z.*flow-2*l(1)*(z-u))./max(curv,1e-8),p.L(i),p.U(i));
        if max(abs(target-z))<3e-14, break, end
        z=target;
    end
elseif free(1)
    z=conditionalZ(p,i,u,y(2)-y(1),h,exposure,l(1));
elseif free(2)
    sq=z.^2; if product, sq=mean(sq); end
    V=clip(y+(base+h*sq*signFlow)/den,p.xlo,p.xhi);
end
V=V+zeros(numel(u),2);
if nargout<3, return, end
az=free(1)&z>p.L(i)&z<p.U(i); av=double(free(2)&V>p.xlo&V<p.xhi)/den;
dz=z-u; dv=V-y; fp=2*h*z; curv=2*l(1)-2*h*(V(:,2)-V(:,1));
if product && all(free)
    iz=az./max(curv,realmin); open=av(1,:)>0; vInv=zeros(2);
    H=den*eye(2)-mean(iz.*fp.^2)*(signFlow'*signFlow);
    if any(open), vInv(open,open)=H(open,open)\eye(nnz(open)); end
    mix=mean(dz.*iz.*fp)*signFlow;
    h11=mean(dz.^2.*iz)+mix*vInv*mix'; h12=mix*vInv*dv(1,:)'; h22=dv(1,:)*vInv*dv(1,:)';
else
    iz=az./max(curv-sum(av,2).*fp.^2,realmin);
    mix=sum(av.*dv.*signFlow,2).*fp;
    h11=mean(dz.^2.*iz); h12=mean(dz.*iz.*mix); h22=mean(sum(av.*dv.^2,2)+iz.*mix.^2);
end
S=4*[h11,h12;h12,h22];
end

function z=conditionalZ(p,i,u,v,H,T,l)
% Solve the scalar conditional demand maximization on its support.
z=clip((2*l*u-T)./max(2*l-2*H*v,realmin),p.L(i),p.U(i));
end

function val=meanCost(p,i,x,z,V)
% Evaluate the empirical market cost at the specified offer and transport atoms.
val=.5*p.a(i)*x^2-p.price(i)*x-(p.e(i)+p.r(i)*x)*mean(z) ...
    +p.c(i)*x*mean(V(:,1)+V(:,2))+p.h(i)*mean(z.^2.*(V(:,2)-V(:,1)));
end

function [x,s]=equilibrium(p,u,mode)
% Solve the selected game's projected stationarity conditions for all five offers.
x=.45*ones(1,5); warm=cell(1,5); s=cell(1,5);
for it=1:100
    g=zeros(1,5);
    for i=1:5
        s{i}=localSaddle(p,i,u{i},x(i),x(p.jj(i,:)),mode,warm{i});
        warm{i}=s{i}.l; g(i)=s{i}.grad;
    end
    next=clip(x-g./p.a,p.xlo,p.xhi);
    if norm(next-x,inf)<2e-12, break, end
    x=next;
end
assert(it<100,'Equilibrium iteration failed.');
end

function g=robustGap(p,u,x)
% Bound each player's original-game best-response improvement at a given profile.
for i=1:5
    y=x(p.jj(i,:)); a=localSaddle(p,i,u{i},x(i),y,'joint');
    fun=@(v) ownGradient(p,i,u{i},v,y);
    if fun(p.xlo)>=0, br=p.xlo; elseif fun(p.xhi)<=0, br=p.xhi;
    else, br=fzero(fun,[p.xlo,p.xhi],optimset('TolX',2e-13,'Display','off')); end
    b=localSaddle(p,i,u{i},br,y,'joint');
    g.br(i)=br; g.point(i)=max(0,a.value-b.value);
    if abs(a.value-b.value)<5e-9
        mid=ownGradient(p,i,u{i},(x(i)+br)/2,y);
        g.point(i)=max(0,(x(i)-br)*(a.grad+4*mid+b.grad)/6);
    end
    g.low(i)=max(0,a.primal-b.upper); g.high(i)=max(0,a.upper-b.primalBR);
    g.pd(i)=max(a.pd,b.pd); g.value(i)=a.value;
end
end

function d=ownGradient(p,i,u,x,y)
% Evaluate the original robust cost derivative for a unilateral offer.
s=localSaddle(p,i,u,x,y,'joint'); d=s.grad;
end

function c=certificates(p,s)
% Evaluate the prior, posterior and interior certificates of Proposition 12.
for i=1:5
    r=s{i}.r; l=s{i}.l; rad=[p.eps(i);p.rho(i)]; R=p.hi(:,i)-p.lo(:,i);
    c.post(i)=l'*(rad.^2-r.^2)+[p.lz(i),p.ly(i)]*max(0,r-rad);
    c.pri(i)=p.lo(:,i)'*(rad.^2)+.5*p.nu(i)*(R'*R);
    c.linear(i)=.25*p.nu(i)*sum(max(0,p.untruncated(:,i)-p.lo(:,i)).^2);
    c.general(i)=p.nu(i)*p.hi(:,i)'*R;
    if any(p.anchor(:,i)~=p.lo(:,i)), c.linear(i)=c.general(i); end
    c.lower(:,i)=l-p.lo(:,i); c.upper(:,i)=p.hi(:,i)-l;
end
c.perPlayer=min(c.pri,c.post);
end

function [x,xNom,margin]=populationLimits(p,P)
% Compute the two archive-population equilibria and their uniqueness margins.
lb=max(p.xlo,(p.price+p.r.*p.L-2*p.c*p.xhi)./p.a);
ub=min(p.xhi,(p.price+p.r.*p.U-2*p.c*p.xlo)./p.a);
margin.contraction=1-max(2*p.c./p.a);
for i=1:5
    rivals=p.jj(i,:); u=P(:,i); a=p.c(i)*lb(i); b=p.h(i)*p.L(i)^2;
    edge=min([lb(rivals)-p.xlo,p.xhi-ub(rivals)]);
    margin.yLower(i)=min(edge,hypot(a,b)*sqrt(2)/(2*p.lo(2,i)))-p.rho(i);
    [~,~,small]=derivatives(p,i,lb(i),u,[0 0]); [~,~,big]=derivatives(p,i,ub(i),u,[0 0]);
    rmsMin=sqrt(mean(sum(small.^2,2))); % 2 E[(cx)^2 + h^2 z^4] increases in x.
    margin.box(i)=min([lb(rivals)-p.xlo+p.rho(i)*min(0,min(small,[],1))/rmsMin,...
        p.xhi-ub(rivals)-p.rho(i)*max(0,max(big,[],1))/rmsMin]);
end
assert(all(margin.box>0) && all(margin.yLower>0) && margin.contraction>0,'Population geometric certificate failed.');
for strategic=0:1
    x=p.price./p.a;
    for it=1:60
        g=zeros(1,5);
        for i=1:5
            u=P(:,i); rivals=x(p.jj(i,:)); [~,~,gy]=derivatives(p,i,x(i),u,rivals);
            V=rivals+strategic*p.rho(i)*gy/sqrt(mean(sum(gy.^2,2)));
            g(i)=mean(derivatives(p,i,x(i),u,V));
        end
        nx=clip(x-g./p.a,p.xlo,p.xhi); if norm(nx-x,inf)<1e-14, break, end
        x=nx;
    end
    assert(it<60); if ~strategic, xNom=x; end
end
margin.lb=lb; margin.ub=ub;
end

function [cost,gap]=stochastic(p,u,x,kernel)
% Evaluate expected cost and best-response gain under the conditional execution law.
cost=zeros(1,5); gap=cost;
for i=1:5
    z=u{i}; y=x(p.jj(i,:)); V=y;
    if kernel
        upper=.2+.6*(z>=p.threshold(i));
        % Two equally likely line-flow directions span both exposed rivals.
        B=[.8 .6;.6 -.8]; V=zeros(numel(z),2);
        for direction=1:2
            delta=p.shift(i)*B(direction,:);
            V=V+.5*(upper.*clip(y+delta,p.xlo,p.xhi)+(1-upper).*clip(y-delta,p.xlo,p.xhi));
        end
        V=(1-p.pActive)*y+p.pActive*V;
    end
    cost(i)=meanCost(p,i,x(i),z,V);
    dd=mean(derivatives(p,i,x(i),z,V));
    br=clip(x(i)-dd/p.a(i),p.xlo,p.xhi);
    gap(i)=max(0,cost(i)-meanCost(p,i,br,z,V));
end
end

function A=auditFoundation(p,u,x,base)
% Evaluate saddle-map, gradient and operator checks on the baseline sample.
for i=1:5
    y=x(p.jj(i,:)); v=x(i)+.035; h=2e-5;
    l=localSaddle(p,i,u{i},v-h,y,'regular'); r=localSaddle(p,i,u{i},v+h,y,'regular');
    s=localSaddle(p,i,u{i},v,y,'regular'); A.danskin(i)=abs((r.value-l.value)/(2*h)-s.grad);
    a=base{i}; z2=.8*a.z+.2*u{i}; v2=.8*a.v+.2*y; l2=.9*a.l+.1*p.hi(:,i);
    [d1,H1]=operatorBlock(p,i,u{i},x(i),y,a.z,a.v,a.l);
    [d2,H2]=operatorBlock(p,i,u{i},x(i),y,z2,v2,l2);
    dz=[a.z-z2,a.v-v2]; dl=a.l-l2;
    dist=dl'*dl+mean(sum(dz.^2,2)); dPsi=norm(d1-d2)^2+mean(sum((H1-H2).^2,2));
    A.secant(i)=(dl'*(d1-d2)+mean(sum(dz.*(H1-H2),2)))/dist;
    A.lipQ(i)=sqrt(dPsi/dist); A.hSecant(i)=sqrt(sum((s.l-a.l).^2)+mean(sum((s.v-a.v).^2,2)+(s.z-a.z).^2))/.035;
    o=localSaddle(p,i,u{i},x(i),y,'joint'); A.delta(i)=a.value-o.value;
    A.pseudo(i)=abs(x(i)-clip(x(i)-a.grad,p.xlo,p.xhi));
    om=localSaddle(p,i,u{i},v,y,'joint'); A.lipCost(i)=abs(om.value-o.value)/.035;
    dis=o.v-y; A.displacementEigen(i)=min(eig(dis'*dis/numel(o.z)));
end
end

function [d,H]=operatorBlock(p,i,u,x,y,z,v,l)
% Return the saddle operator and its local cost block in the weighted metric.
dz=z-u; dv=v-y;
d=[p.eps(i)^2-mean(dz.^2);p.rho(i)^2-mean(sum(dv.^2,2))]+p.nu(i)*(l-p.anchor(:,i));
[~,gz,gy]=derivatives(p,i,x,z,v);
H=[-gz+2*l(1)*dz,-gy+2*l(2)*dv];
end

function a=layout(s,p)
% Index the estimates, multipliers and sample coordinates of the distributed state.
a.N=25; a.ix=reshape(1:25,5,5);
for i=1:5
    a.opp{i}=setdiff(1:5,i,'stable'); [~,a.active{i}]=ismember(p.jj(i,:),a.opp{i});
    a.l{i}=a.N+(1:2); a.N=a.N+2; n=numel(s{i});
    a.z{i}=reshape(a.N+(1:5*n),n,5); a.N=a.N+5*n;
end
end

function state=stackState(s,X,q,a)
% Pack the estimates and local saddle coordinates into the full ODE state.
state=zeros(a.N,1); state(1:25)=X(:);
for i=1:5
    block=[q{i}.z,repmat(X(i,a.opp{i}),numel(s{i}),1)];
    block(:,1+a.active{i})=q{i}.v;
    state(a.l{i})=q{i}.l; state(a.z{i})=block;
end
end

function dy=projectedRHS(Y,p,t,u,a,weighted)
% Evaluate the projected dynamics in fast time for either sample metric.
% Time u=beta*t/tau. Every estimate and every strategic coordinate evolves.
X=reshape(Y(1:25),5,5); dy=zeros(a.N,1); slow=-t.gamma*(p.lap*X);
for i=1:5
    n=numel(u{i}); Z=reshape(Y(a.z{i}),n,5); z=Z(:,1); V=Z(:,2:end);
    l=Y(a.l{i}); active=a.active{i}; y=X(i,a.opp{i}); dz=z-u{i}; dv=V-y;
    [gx,gz,gy]=derivatives(p,i,X(i,i),z,V(:,active));
    slow(i,i)=slow(i,i)-mean(gx);
    dl=[mean(dz.^2)-p.eps(i)^2;mean(sum(dv.^2,2))-p.rho(i)^2]-p.nu(i)*(l-p.anchor(:,i));
    vy=-2*l(2)*dv; vy(:,active)=vy(:,active)+gy; dZ=[gz-2*l(1)*dz,vy];
    if ~weighted, dZ=dZ/n; end
    zl=[p.L(i),repmat(p.xlo,1,4)]; zh=[p.U(i),repmat(p.xhi,1,4)];
    dy(a.l{i})=clip(dl,(p.lo(:,i)-l)/t.beta,(p.hi(:,i)-l)/t.beta);
    dy(a.z{i})=clip(dZ,(zl-Z)/t.beta,(zh-Z)/t.beta);
end
dy(1:25)=reshape(t.tau/t.beta*clip(t.alpha*slow,p.xlo-X,p.xhi-X),25,1);
end

function [Y0,eq]=initial(p,u,a,x,s,id)
% Construct a feasible initial state and its equilibrium reference.
eq=stackState(u,repmat(x,5,1),s,a);
reference=p.price./p.a;
X=repmat(reference,5,1)+.014*reshape(sin((1:25)*1.71+id),5,5);
X(1:6:end)=reference+.095*sin((1:5)*1.79+id);
Y0=eq; Y0(1:25)=X(:);
for i=1:5
    local=localSaddle(p,i,u{i},X(i,i),X(i,p.jj(i,:)),'regular');
    nominal=[u{i},repmat(X(i,a.opp{i}),numel(u{i}),1)];
    Z=nominal; Z(:,1)=local.z; Z(:,1+a.active{i})=local.v;
    Z=.965*Z+.035*nominal;
    Y0(a.z{i})=Z;
    Y0(a.l{i})=clip(local.l+[.010+.002*id;.013+.002*cos(i)],p.lo(:,i),p.hi(:,i));
end
end

function d=wnorm(y,a)
% Compute the sample-weighted norm of the fast variables.
d=0;
for i=1:5
    z=y(a.z{i}); d=d+sum(y(a.l{i}).^2)+sum(z(:).^2)/size(z,1);
end
d=sqrt(d);
end

function R=dynamicsStudy(p,t,u,x,s,pool)
% Integrate and cross-check the heterogeneous full-state trajectories in Figure 1.
a=layout(u,p); st=max(1,t.beta/t.tau/t.alpha);
uf=unique([0 logspace(-2,1.45,34) logspace(1.5,log10(st*12000),210) st*[.025:.025:1.65, .175:.15:2.5,2.7:.38:11,12:5:120,150,200,280,400,600,900,1600,3200,6500,12000]]);
% Stop while the full-state bound is above the resolution of this integrator.
stopSlow=min(12000,log(t.c1/2e-6)*t.alpha/t.c2);
uf=unique([uf(uf<stopSlow*st),stopSlow*st]);
m=numel(uf); R.fastTime=uf(:); R.time=uf(:)*(t.tau/t.beta); R.slowTime=R.time*t.alpha;
R.mesh=.030; R.stageTol=3e-12;
for run=1:4
    id=min(run,3); if run==4, id=1; end
    [y0,eq]=initial(p,u,a,x,s,id); mesh=R.mesh;
    if run==4, mesh=mesh/2; end
    [Y,R.steps(run),R.fallback(run)]=integrateStiff(p,t,u,a,uf,y0,mesh);
    fprintf('  heterogeneous trajectory %d, %d implicit steps\n',run,R.steps(run));
    if run==4
        R.refineX=max(abs(Y(:,1:25)-R.Y(:,1:25)),[],'all');
        R.refineQ=0; for j=1:m, R.refineQ=max(R.refineQ,wnorm((Y(j,:)-R.Y(j,:))',a)); end
        continue
    end
    R.E0(run)=norm(y0(1:25)-eq(1:25))+wnorm(y0-eq,a);
    warm=cell(1,5);
    for j=1:m
        state=Y(j,:)'; X=reshape(state(1:25),5,5); loc=cell(1,5);
        faceMargin=[inf,inf]; argumentMargin=faceMargin;
        for i=1:5
            loc{i}=localSaddle(p,i,u{i},X(i,i),X(i,p.jj(i,:)),'regular',warm{i}); warm{i}=loc{i}.l;
            Z=state(a.z{i}); l=state(a.l{i});
            used=[mean((Z(:,1)-u{i}).^2);mean(sum((Z(:,2:end)-X(i,a.opp{i})).^2,2))];
            arg=l-t.beta*([p.eps(i)^2;p.rho(i)^2]-used+p.nu(i)*(l-p.anchor(:,i)));
            faceMargin=min(faceMargin,[min(l-p.lo(:,i)),min(p.hi(:,i)-l)]);
            argumentMargin=min(argumentMargin,[min(arg-p.lo(:,i)),min(p.hi(:,i)-arg)]);
        end
        R.lambdaFace(j,:,run)=faceMargin; R.lambdaArgument(j,:,run)=argumentMargin;
        hs=stackState(u,X,loc,a);
        R.err(j,:,run)=[norm(diag(X)'-x),norm(X-mean(X,1),'fro'),wnorm(state-hs,a)];
        R.full(j,run)=norm(state(1:25)-eq(1:25))+wnorm(state-eq,a);
    end
    if run==1
        R.Y=Y; R.X=Y(:,diag(a.ix)); R.y0=y0; R.eq=eq; R.layout=a;
        for i=1:5, R.lambda(:,:,i)=Y(:,a.l{i}); end
    end
end
R.bound=t.c1*exp(-t.c2*R.time).*R.E0;
R.fixedPoint=norm(projectedRHS(eq,p,t,u,a,true),inf);
take=find(uf<=6); rhs=@(~,y)projectedRHS(y,p,t,u,a,true);
[tv,check]=ode45(rhs,uf(take),R.y0,odeset('RelTol',2e-8,'AbsTol',2e-11,'MaxStep',.06));
assert(numel(tv)==numel(take));
R.directX=max(abs(check(:,1:25)-R.Y(take,1:25)),[],'all');
R.directQ=0; for j=1:numel(take), R.directQ=max(R.directQ,wnorm((check(j,:)-R.Y(take(j),:))',a)); end
R.invariance=0;
for i=1:5
    zz=reshape(R.Y(:,a.z{i}(:)),m,[],5); lows=[p.L(i) repmat(p.xlo,1,4)]; highs=[p.U(i) repmat(p.xhi,1,4)];
    R.invariance=max([R.invariance,max(reshape(lows,1,1,5)-zz,[],'all'),max(zz-reshape(highs,1,1,5),[],'all'),max(p.lo(:,i)'-R.lambda(:,:,i),[],'all'),max(R.lambda(:,:,i)-p.hi(:,i)',[],'all')]);
end
R.invariance=max([R.invariance,p.xlo-min(R.Y(:,1:25),[],'all'),max(R.Y(:,1:25),[],'all')-p.xhi]);
% Cold stress uses public box limits and samples only, with all estimates,
% both multipliers and every transport coordinate far from their saddle.
Xcold=p.xlo+(p.xhi-p.xlo)*(.1+.8*reshape((1+cos((1:25)*1.37))/2,5,5));
cold=zeros(a.N,1); cold(1:25)=Xcold(:);
for i=1:5
    cold(a.l{i})=.5*(p.lo(:,i)+p.hi(:,i));
    cold(a.z{i})=[u{i},repmat(Xcold(i,a.opp{i}),numel(u{i}),1)];
end
grid=unique([0 1 6 20 .01*st st 10*st 60*st 180*st 380*st]);
[coldY,ncold,back]=integrateStiff(p,t,u,a,grid,cold,.12);
R.cold=struct('start',cold,'fastTime',grid,'offers',coldY(:,diag(a.ix)),'steps',ncold,'fallback',back,...
    'initialError',norm(diag(Xcold)'-x),'terminalError',norm(coldY(end,diag(a.ix))-x));
R.archiveSize=size(pool,1);
end

function [Y,steps,fallback]=integrateStiff(p,t,u,a,grid,y,mesh)
% Integrate the projected ODE on a logarithmic mesh with two-stage SDIRK.
% L-stable, stiffly accurate two-stage SDIRK. Every stage solves the
% projected full ODE. The temporal quadratic in each sample block is kept.
g=1-1/sqrt(2); steps=0; fallback=0; Y=zeros(numel(grid),numel(y)); Y(1,:)=y';
for j=2:numel(grid)
    width=log1p(grid(j))-log1p(grid(j-1)); count=max(1,ceil(width/mesh));
    if grid(j-1)<8
        % Resolve the projected boundary layers at their own physical rate.
        earlyWidth=log1p(grid(j)/t.beta)-log1p(grid(j-1)/t.beta);
        count=max(count,ceil(earlyWidth/(mesh*.20)));
    end
    times=expm1(linspace(log1p(grid(j-1)),log1p(grid(j)),count+1));
    for k=1:count
        dt=times(k+1)-times(k); prev=y;
        y1=implicitStage(p,t,u,a,prev,dt*g);
        base=prev+((1-g)/g)*(y1-prev); y=implicitStage(p,t,u,a,base,dt*g);
        if ~feasible(y,p,a,1e-11)
            y1=implicitStage(p,t,u,a,prev,dt/2); y=implicitStage(p,t,u,a,y1,dt/2);
            fallback=fallback+1;
        end
        steps=steps+1;
    end
    Y(j,:)=y';
end
end

function yes=feasible(y,p,a,tol)
% Check the state against the model boxes at the prescribed tolerance.
yes=all(y(1:25)>=p.xlo-tol & y(1:25)<=p.xhi+tol);
for i=1:5
    l=y(a.l{i}); z=y(a.z{i});
    yes=yes && all(l>=p.lo(:,i)-tol & l<=p.hi(:,i)+tol) && ...
        all(z>=[p.L(i),repmat(p.xlo,1,4)]-tol & z<=[p.U(i),repmat(p.xhi,1,4)]+tol,'all');
end
end

function y=implicitStage(p,t,u,a,base,step)
% Solve one coupled implicit stage for the slow and fast variables.
physical=step*t.tau/t.beta; ds=t.alpha*physical; eta=1/step;
slowRetain=1/(1+physical); fastRetain=1/(1+step/t.beta);
X0=reshape(base(1:25),5,5); X=X0; y=base; warm=cell(1,5);
for rep=1:30
    prev=X; marketGradient=zeros(1,5);
    for i=1:5
        Z0=reshape(base(a.z{i}),[],5); l0=base(a.l{i}); j=a.active{i}; opp=a.opp{i};
        [Z,l]=implicitLocal(p,i,u{i},X(i,i),X(i,opp),j,Z0,l0,eta,fastRetain,warm{i});
        y(a.z{i})=Z; y(a.l{i})=l; warm{i}=l;
        marketGradient(i)=mean(derivatives(p,i,X(i,i),Z(:,1),Z(:,1+j)))-p.a(i)*X(i,i);
    end
    % Resolve consensus exactly in the constant eigenspace, even for large steps.
    resolvent=ones(5)/5+(t.modes./(1+ds*t.gamma*t.spectrum(2:end)'))*t.modes';
    Yfree=resolvent*X0;
    for i=1:5
        lo=slowRetain*X0(:,i)+(1-slowRetain)*p.xlo; hi=slowRetain*X0(:,i)+(1-slowRetain)*p.xhi;
        column=resolvent(:,i);
        cand=Yfree(:,i)-column*(ds*(marketGradient(i)+p.a(i)*Yfree(i,i))/(1+ds*p.a(i)*column(i)));
        if any(cand<lo-4e-14 | cand>hi+4e-14)
            mat=eye(5)+ds*t.gamma*p.lap; mat(i,i)=mat(i,i)+ds*p.a(i);
            rhs=X0(:,i); rhs(i)=rhs(i)-ds*marketGradient(i); cand=boxLinear(mat,rhs,lo,hi);
        end
        X(:,i)=cand;
    end
    if max(abs(prev-X),[],'all')<3e-12, break, end
end
assert(rep<30,'Coupled implicit-stage solve failed'); y(1:25)=X(:);
end

function x=boxLinear(A,b,lo,hi)
% Solve the box-constrained linear optimality system for one estimate column.
x=clip(A\b,lo,hi);
for it=1:24
    g=A*x-b; active=(x<=lo+1e-14 & g>0)|(x>=hi-1e-14 & g<0); free=~active;
    x(free)=A(free,free)\(b(free)-A(free,active)*x(active)); x=clip(x,lo,hi);
    if norm(x-clip(x-(A*x-b),lo,hi),inf)<1e-11, return, end
end
error('Slow projected implicit solve failed');
end

function [Z,l]=implicitLocal(p,i,u,x,opp,j,Z0,l0,eta,retain,l)
% Solve the projected local stage for both budgets and every sample coordinate.
% Solve the full projected SDIRK stage in each translated sample box.
lo=retain*l0+(1-retain)*p.lo(:,i); hi=retain*l0+(1-retain)*p.hi(:,i);
zl=retain*Z0+(1-retain)*[p.L(i) repmat(p.xlo,1,4)]; zh=retain*Z0+(1-retain)*[p.U(i) repmat(p.xhi,1,4)];
if isempty(l), l=clip(l0,lo,hi); end
h=p.h(i); exposure=p.e(i)+p.r(i)*x; z=clip(Z0(:,1),zl(:,1),zh(:,1)); signFlow=[-1 1];
for it=1:50
    den=2*l(2)+eta; V0=(2*l(2)*opp+eta*Z0(:,2:end))/den;
    V0(:,j)=V0(:,j)+p.c(i)*x/den;
    for inner=1:22
        activeV=clip(V0(:,j)+(h/den)*z.^2*signFlow,zl(:,1+j),zh(:,1+j));
        flow=activeV(:,2)-activeV(:,1); fp=2*h*z;
        open=activeV>zl(:,1+j)&activeV<zh(:,1+j);
        curv=eta+2*l(1)-2*h*flow-sum(open,2).*fp.^2/den;
        nz=clip(z+(-exposure+fp.*flow-2*l(1)*(z-u)-eta*(z-Z0(:,1)))./curv,zl(:,1),zh(:,1));
        if max(abs(nz-z))<8e-14, break, end
        z=nz;
    end
    V=clip(V0,zl(:,2:end),zh(:,2:end)); V(:,j)=activeV; Z=[z,V];
    dz=z-u; dv=V-opp; grad=[p.eps(i)^2-mean(dz.^2);p.rho(i)^2-mean(sum(dv.^2,2))]+p.nu(i)*(l-p.anchor(:,i))+eta*(l-l0);
    if norm(l-clip(l-grad/(1+eta),lo,hi),inf)<8e-13, return, end
    av=(V>zl(:,2:end)&V<zh(:,2:end))/den;
    iz=(z>zl(:,1)&z<zh(:,1))./curv; mix=sum(dv(:,j).*av(:,j).*signFlow,2).*fp;
    h12=4*mean(dz.*mix.*iz);
    Hess=[4*mean(dz.^2.*iz),h12;h12,4*mean(sum(dv.^2.*av,2)+mix.^2.*iz)]+(p.nu(i)+eta)*eye(2);
    free=~((l<=lo+1e-14&grad>=0)|(l>=hi-1e-14&grad<=0)); step=zeros(2,1);
    step(free)=-Hess(free,free)\grad(free); l=clip(l+step*min(1,.5/max(norm(step,inf),realmin)),lo,hi);
end
error('Implicit transport stage failed for player %d',i);
end

function S=scalingStudy(p,t,pool)
% Compare weighted and Euclidean sample updates at five nested sample sizes.
S.K=[20 100 500 2000 5000]; S.u=linspace(0,6,32)';
[allU,allIndex]=drawSample(pool,repmat(max(S.K),1,5)); S.index=allIndex;
for n=1:numel(S.K)
    clock=tic; k=S.K(n); u=cellfun(@(v)v(1:k),allU,'UniformOutput',false);
    [x,s]=equilibrium(p,u,'regular'); a=layout(u,p);
    eq=stackState(u,repmat(x,5,1),s,a); y0=eq;
    for i=1:5
        Z=reshape(y0(a.z{i}),k,5);
        % Move from adversarial transports towards empirical nominal centres.
        Z(:,1)=.55*Z(:,1)+.45*u{i}; Z(:,2:end)=.55*Z(:,2:end)+.45*x(a.opp{i});
        y0(a.z{i})=Z;
    end
    for method=1:2
        rhs=@(~,y)projectedRHS(y,p,t,u,a,method==1);
        options=odeset('RelTol',2e-5,'AbsTol',2e-8,'MaxStep',.16);
        [tt,Y]=ode45(rhs,S.u,y0,options); assert(numel(tt)==numel(S.u));
        for j=1:numel(tt), S.error(j,n,method)=wnorm(Y(j,:)'-eq,a)/wnorm(y0-eq,a); end
    end
    S.seconds(n)=toc(clock);
    fprintf('  K=%d both fast transients %.2f s\n',k,S.seconds(n));
end
end

function S=certificateStudy(p,u,d,xstar,t,c,pool,holdout)
% Evaluate equilibrium and trajectory certificates for Figure 2 and Corollary 20.
S.nu=unique([logspace(-4,-1,10) .25 p.nu(1)]);
for k=1:numel(S.nu)
    v=settings(p,p.eps,p.rho,S.nu(k)); [x,local]=equilibrium(v,u,'regular'); C=certificates(v,local); g=robustGap(v,u,x);
    S.x(k,:)=x; S.gap(k)=max(g.point); S.interval(k,:)=[max(g.low),max(g.high)];
    S.post(k)=max(C.post); S.pri(k)=max(C.pri); S.linear(k)=max(C.linear); S.general(k)=max(C.general);
    S.minInterior(k)=min(C.lower,[],'all');
    S.primitiveMu(k)=monotonicity(v);
end
S.slopeGap=logSlope(S.nu(1:4),S.gap(1:4)); S.slopePost=logSlope(S.nu(1:4),S.post(1:4));
S.trajectoryIndex=unique([1,nearIndices(log10(1+min(p.a)*d.slowTime),linspace(0,log10(1+min(p.a)*d.slowTime(end)),62)),numel(d.time)]);
ix=S.trajectoryIndex; S.time=d.time(ix); S.omega=c.perPlayer+2*t.c1*d.E0(1)*exp(-t.c2*S.time).*p.lphi;
S.eta=S.omega+2*(p.lz.*p.eps+p.ly.*p.rho);
P=num2cell(pool,1); H=num2cell(holdout,1);
for n=1:numel(ix)
    x=d.X(ix(n),:); g=robustGap(p,u,x);
    S.trajGap(n,:)=g.point; S.trajUpper(n,:)=g.high;
    [S.trainCost(n,:),S.trainGap(n,:)]=stochastic(p,P,x,true);
    [S.holdCost(n,:),S.holdGap(n,:)]=stochastic(p,H,x,true);
end
for i=1:5
    rr=localSaddle(p,i,P{i},xstar(i),xstar(p.jj(i,:)),'strategic');
    orig=localSaddle(p,i,u{i},xstar(i),xstar(p.jj(i,:)),'joint');
    [curr,~]=stochastic(p,P,xstar,true); [nom,~]=stochastic(p,P,xstar,false);
    w=quadPlan(numel(u{i}),numel(P{i})); dist=wasserstein(sort(u{i}),sort(P{i}),w);
    S.W2(i)=dist; S.lemma23Margin(i,:)=[p.lz(i)*(p.eps(i)+dist)-abs(orig.value-rr.value),...
        p.ly(i)*p.rho(i)-abs(rr.value-nom(i)),orig.value-rr.value,...
        2*p.lz(i)*p.eps(i)-(orig.value-rr.value),rr.value-curr(i),...
        2*p.ly(i)*p.rho(i)-(rr.value-curr(i)),orig.value-curr(i),...
        2*(p.lz(i)*p.eps(i)+p.ly(i)*p.rho(i))-(orig.value-curr(i))];
end
end

function q=quadPlan(n,m)
% Construct the exact one-dimensional empirical quantile integration weights.
% Integrate the empirical inverse CDF difference exactly over quantile cells.
e=unique([0;(1:n)'*m;(1:m)'*n]); mid=e(1:end-1)+e(2:end);
q.i=1+floor(mid/(2*m)); q.j=1+floor(mid/(2*n)); q.w=diff(e)/(n*m);
end

function d=wasserstein(sortedA,sortedB,q)
% Compute empirical Wasserstein distance using the merged quantile grid.
d=sqrt(sum(q.w.*(sortedA(q.i)-sortedB(q.j)).^2));
end

function v=logSlope(x,y)
% Fit a straight line in logarithmic coordinates and return its slope.
f=polyfit(log(x(:)),log(y(:)),1); v=f(1);
end

function M=statisticalStudy(p,P,H,width)
% Evaluate coverage, holdout performance and both limits over nested sample sizes.
M.K=[10 30 100 300 1000 3000 10000]; R=80; M.statNu=1; M.R=R; m=numel(M.K);
[M.popRob,M.popNom,M.limitMargin]=populationLimits(p,P);
pc=num2cell(P,1); hc=num2cell(H,1); sp=sort(P); sh=sort(H);
% Fixed-nu terminal reference for panel (b). Even at epsilon=0 the dual
% regularizer gives a finite multiplier bounded by anchor + diameter^2 / nu.
pref=settings(p,zeros(1,5),p.rho,M.statNu);
pref.hi(1,:)=pref.anchor(1,:)+(p.U-p.L).^2/M.statNu; [M.popReg,~]=equilibrium(pref,pc,'regular');
[~,gv]=stochastic(p,hc,M.popReg,true); M.gapRef=max(gv);
for k=1:m
    n=M.K(k); M.eps(k,:)=width*(log(200)/(2*n))^.25;
    M.dkw(k,:)=(p.U-p.L)*(log(200)/(2*n))^.25;
    M.epsSeq(k,:)=M.eps(k,:);
    M.nuSeq(k)=10/n; M.rhoSeq(k,:)=p.rho*(10/n)^.25;
    A{k}=settings(p,M.eps(k,:),p.rho,M.statNu); %#ok<AGROW>
    B{k}=settings(p,M.epsSeq(k,:),p.rho,M.nuSeq(k)); %#ok<AGROW>
    C{k}=settings(p,M.epsSeq(k,:),M.rhoSeq(k,:),M.nuSeq(k)); %#ok<AGROW>
    M.nuHighX(k)=max(M.nuSeq(k)*C{k}.hi(1,:).^2); M.nuHighY(k)=max(M.nuSeq(k)*C{k}.hi(2,:).^2);
    v=B{k}; Rbox=v.hi-v.lo;
    M.priorDecomp(k,:)=sum(v.lo.*[v.eps;v.rho].^2+.5*v.nu.*Rbox.^2,1);
    M.floorProof(k,:)=min(v.nu.*(v.anchor-v.lo)-[v.eps;v.rho].^2,[],1);
    tg=gains(A{k}); M.muF(k)=tg.muF; M.terminalGains(k,:)=[tg.gamma,tg.alpha,tg.beta,tg.tau];
    wP{k}=quadPlan(n,size(P,1)); wH{k}=quadPlan(n,size(H,1)); %#ok<AGROW>
end
M.index=zeros(max(M.K),5,R,'uint32'); M.seconds=zeros(R,m);
for r=1:R
    ix=randi(size(P,1),max(M.K),5); M.index(:,:,r)=uint32(ix);
    for k=1:m
        clock=tic; n=M.K(k); u=cell(1,5);
        for i=1:5
            u{i}=P(ix(1:n,i),i); v=sort(u{i});
            M.wp(r,k,i)=wasserstein(v,sp(:,i),wP{k}); M.wh(r,k,i)=wasserstein(v,sh(:,i),wH{k});
        end
        [x,loc]=equilibrium(A{k},u,'regular'); cl=certificates(A{k},loc);
        [co,g]=stochastic(p,hc,x,true); [ct,gt]=stochastic(p,pc,x,true);
        M.holdCost(r,k,:)=co; M.trainCost(r,k,:)=ct; M.posterior(r,k,:)=cl.perPlayer; M.gap(r,k)=max(g); M.trainGap(r,k)=max(gt);
        M.terminalMargin(r,k)=min(cl.perPlayer+2*(p.lz.*A{k}.eps+p.ly.*p.rho)-gt);
        M.x(r,k,:)=x; M.fixedFloor(r,k)=min(cl.lower,[],'all');
        [x1,s1]=equilibrium(B{k},u,'regular'); [x2,~]=equilibrium(C{k},u,'regular');
        M.xI(r,k,:)=x1; M.xII(r,k,:)=x2; M.errI(r,k)=norm(x1-M.popRob); M.errII(r,k)=norm(x2-M.popNom);
        l=cell2mat(cellfun(@(v)v.l,s1,'UniformOutput',false)); M.innerMargin(r,k)=min(l(2,:)-B{k}.lo(2,:)); M.allFloorI(r,k)=min(l-B{k}.lo,[],'all');
        M.seconds(r,k)=toc(clock);
    end
    if mod(r,20)==0, fprintf('  %d/%d nested independent replications\n',r,R); end
end
for k=1:m
    hit=all(squeeze(M.wp(:,k,:))<=M.eps(k,:),2); M.hit(:,k)=hit;
    M.hitHO(:,k)=all(squeeze(M.wh(:,k,:))<=M.eps(k,:),2);
    M.ratioA(:,k)=max(squeeze(M.wp(:,k,:))./M.eps(k,:),[],2);
    M.ratioH(:,k)=max(squeeze(M.wh(:,k,:))./M.eps(k,:),[],2);
    assert(isequal(hit,M.ratioA(:,k)<=1)&&isequal(M.hitHO(:,k),M.ratioH(:,k)<=1));
    M.cover(k)=mean(hit); M.coverHO(k)=mean(M.hitHO(:,k));
    M.wilson(k,:)=wilson(sum(hit),R); M.wilsonHO(k,:)=wilson(sum(M.hitHO(:,k)),R);
end
M.decompExo=2*M.eps.*p.lz; M.decompY=2*p.ly.*p.rho;
M.decompTotal=M.decompExo+M.decompY+M.priorDecomp;
[M.globalTotal,M.worstPlayer]=max(M.decompTotal,[],2);
pick=sub2ind(size(M.decompTotal),(1:m)',M.worstPlayer);
M.globalParts=[M.priorDecomp(pick),M.decompExo(pick),reshape(M.decompY(M.worstPlayer),[],1)];
M.slope=[logSlope(M.K(end-3:end),median(M.errI(:,end-3:end))),logSlope(M.K(end-3:end),median(M.errII(:,end-3:end)))];
contrast=reshape(M.popNom-M.popRob,1,1,5);
M.pairError=sqrt(sum((M.xII-M.xI-contrast).^2,3));
M.pairFraction=sum((M.xII-M.xI).*contrast,3)/sum(contrast.^2,'all');
% Independent large-K terminal check with the full distributed ODE and a
% displaced initial profile. Use the first archived replication unchanged.
clock=tic; n=M.K(end); v=A{end}; t=gains(v);
for i=1:5, u{i}=P(double(M.index(:,i,1)),i); end
x=reshape(M.x(1,end,:),1,5); X=repmat(x,5,1); a=layout(u,v);
xx=x+[.038,-.032,.035,-.041,.030]; local=cell(1,5); sl=local;
for i=1:5
    local{i}=localSaddle(v,i,u{i},x(i),x(p.jj(i,:)),'regular');
    sl{i}=localSaddle(v,i,u{i},xx(i),xx(p.jj(i,:)),'regular');
end
eq=stackState(u,X,local,a); y0=stackState(u,repmat(xx,5,1),sl,a);
ratio=t.beta/(t.tau*t.alpha); grid=[0,.5,6,64,sqrt(ratio),.01*ratio,.3*ratio,ratio,4*ratio,12*ratio,36*ratio,90*ratio,180*ratio,380*ratio];
[trajectory,steps,fallback]=integrateStiff(v,t,u,a,grid,y0,.23);
M.largeCheck=struct('K',n,'x0',xx,'reference',x,'x',trajectory(:,diag(a.ix)),'slowTime',grid'/ratio,...
    'steps',steps,'fallback',fallback,'states',a.N,'mesh',.23,'initialError',norm(xx-x),...
    'finalError',norm(trajectory(end,diag(a.ix))-x),'finalQ',wnorm(trajectory(end,:)'-eq,a),...
    'referenceRHS',norm(projectedRHS(eq,v,t,u,a,true),inf),'seconds',toc(clock));
CL=certificates(v,local); initialError=norm(y0(1:25)-eq(1:25))+wnorm(y0-eq,a);
for j=1:numel(grid)
    [~,trueGap]=stochastic(v,pc,trajectory(j,diag(a.ix)),true);
    time=grid(j)*t.tau/t.beta;
    eta=CL.perPlayer+2*v.lphi*t.c1*initialError*exp(-t.c2*time)+2*(v.lz.*v.eps+v.ly.*v.rho);
    M.largeCheck.archiveGap(j,:)=trueGap; M.largeCheck.sneEnvelope(j,:)=eta;
end
fprintf('  full K=10000 terminal ODE check %.3g in %.2f s\n',M.largeCheck.finalError,M.largeCheck.seconds);
end

function ci=wilson(s,n)
% Return a two-sided 95 percent Wilson score interval.
z=1.95996398454005; a=s/n; den=1+z^2/n;
ctr=(a+z^2/(2*n))/den; half=z*sqrt(a*(1-a)/n+z^2/(4*n^2))/den;
ci=[max(0,ctr-half),min(1,ctr+half)];
end

function M=ambiguityStudy(p,u,xreg,base)
% Solve the four ambiguity models and the two one-budget sensitivity sweeps.
M.names={'joint','product','exogenous','nominal'}; [common,~]=equilibrium(p,u,'nominal');
for m=1:4
    [x,loc]=equilibrium(p,u,M.names{m}); M.x(m,:)=x;
    for i=1:5
        a=localSaddle(p,i,u{i},common(i),common(p.jj(i,:)),M.names{m});
        M.commonCost(m,i)=a.value; M.cost(m,i)=loc{i}.value; M.pd(m,i)=loc{i}.pd;
    end
end
M.common=common; M.gain=M.commonCost(1,:)-M.commonCost(2,:);
M.factor=0.6:0.1:1.4;
fixed=cell2mat(cellfun(@(v)v.l,base,'UniformOutput',false));
for axis=1:2
    for k=1:numel(M.factor)
        scales=[1 1]; scales(axis)=M.factor(k); v=settings(p,p.eps*scales(1),p.rho*scales(2),p.nu);
        v.fixed=fixed; % The proxy keeps the baseline dual box and both calibrated multipliers.
        [x,loc]=equilibrium(v,u,'regular'); cm=certificates(v,loc);
        M.lower(:,:,k,axis)=cm.lower; M.upper(:,:,k,axis)=cm.upper; pp=v; pp.lo=p.lo; pp.hi=p.hi; [xf,~]=equilibrium(pp,u,'fixed');
        g=robustGap(v,u,x); gf=robustGap(v,u,xf);
        M.xr(k,:,axis)=x; M.xf(k,:,axis)=xf; M.gr(k,axis)=max(g.point); M.gf(k,axis)=max(gf.point); M.regHigh(k,axis)=max(g.high); M.fixedLow(k,axis)=max(gf.low);
    end
end
M.baseline=xreg; M.fixed=fixed;
end

function makeFigures(root,p,t,xreg,xdr,D,S,C,M,Q)
% Export the nine manuscript panels and three row previews from numerical results.
out=fullfile(root,'figures'); if ~isfolder(out), mkdir(out); end
names={'fig1a_offers','fig1b_errors','fig1c_scaling','fig2a_certificates','fig2b_response',...
    'fig2c_exploitability','fig3a_coverage','fig3b_holdout','fig3c_limits'};
% High-contrast palette: DE blue, AT crimson, FR teal, BE amber, NL violet; dark charcoal reference.
pal=[.000 .365 .720; .800 .110 .110; .000 .560 .430; .860 .480 .000; .450 .120 .560];
marks={'o','s','^','d','v'}; st={'-','--','-.',':','-'}; reference=[.12 .12 .12];

[f,a]=panel('Regional offers','Slow time $s=\alpha t$','Offer $x_i$ (p.u.)'); h=gobjects(7,1);
for i=1:5
    plot(a,[0 16],xdr(i)*[1 1],':','Color',pal(i,:),'LineWidth',1.2);
    plot(a,[0 16],xreg(i)*[1 1],'--','Color',pal(i,:),'LineWidth',1.2);
    h(i)=plot(a,D.slowTime,D.X(:,i),'Color',pal(i,:),'Marker',marks{i},...
        'MarkerIndices',nearIndices(D.slowTime,[.8 3.8 8.0 13.2]),'MarkerSize',3.5);
end
xlim(a,[0 16]); ylim(a,[.345 .60]); a.XTick=0:4:16; a.YTick=.35:.05:.60;
at=find(strcmp(p.regions,'AT'),1);
h(6)=plot(a,NaN,NaN,'--','Color',pal(at,:),'LineWidth',1.35);
h(7)=plot(a,NaN,NaN,':','Color',pal(at,:),'LineWidth',1.45);
lg(a,h,[p.regions,{'Reg. NE','DRNE'}],'southeast',3,7.6);
addATInset(a,D.slowTime,D.X(:,at),xreg(at),xdr(at),pal(at,:)); saveFig(f,out,names{1});

[f,a]=panel('Error decomposition','Scaled time $\log_{10}(1+\beta t/\tau)$','Error or decay factor');
u=log10(1+D.fastTime); floorPlot=1e-10;
for j=1:3
    shade(a,u,max(floorPlot,min(D.err(:,j,:),[],3)),max(floorPlot,max(D.err(:,j,:),[],3)),pal(j,:));
end
for j=1:3
    e=D.err(:,j,1); e(e<=0)=NaN;
    h(j)=plot(a,u,e,st{j},'Color',pal(j,:),'Marker',marks{j},...
        'MarkerIndices',nearIndices(u,[.8 3.2 6.2 9.2 12.0]),'MarkerSize',3.4);
end
h(4)=plot(a,u,exp(-t.c2*D.time),':','Color',reference,'LineWidth',1.75);
set(a,'YScale','log','YTick',10.^(-10:2:0),'XTick',0:3:max(u));
xlim(a,[0 max(u)]); ylim(a,[floorPlot 2.2]);
le=lg(a,h(1:4),{'Offer','Consensus','Fast $W$','Rate $e^{-c_2t}$'},'south',2,7.9);
le.ItemTokenSize=[10 6]; shiftLegend(a,le,[.08 .20]); saveFig(f,out,names{2});

[f,a]=panel('Sample-block scaling','Fast time $u=\beta t/\tau$','Relative $W$-error');
for i=1:5
    h(i)=plot(a,S.u,S.error(:,i,1),'-','Color',pal(i,:),'Marker',marks{i},'MarkerIndices',i+2:8:32,'MarkerSize',3.5);
    plot(a,S.u,S.error(:,i,2),'--','Color',pal(i,:),'Marker',marks{i},'MarkerIndices',i+2:8:32,'MarkerSize',3.5);
end
h(6)=plot(a,NaN,NaN,'-','Color',reference,'LineWidth',1.6);
h(7)=plot(a,NaN,NaN,'--','Color',reference,'LineWidth',1.6);
set(a,'YScale','log','XTick',0:2:6,'YTick',[1e-2 1e-1 1]); xlim(a,[0 max(S.u)]);
ylim(a,[1.4e-3,1.55]);
le=lg(a,h,[cellstr(compose('$K=%d$',S.K(1))),cellstr(compose('$%d$',S.K(2:end))),{'Weighted','Euclidean'}],'southwest',2,7.2);
le.ItemTokenSize=[9 5]; shiftLegend(a,le,[.01 .02]);
saveFig(f,out,names{3});

[f,a]=panel('Equilibrium certificates','Regularization $\nu$','DR gap or certificate');
yy=[C.gap(:),C.post(:),C.linear(:),C.pri(:)]; ids=[1 2 3 5];
for j=1:4
    h(j)=plot(a,C.nu,yy(:,j),st{j},'Color',pal(ids(j),:),'Marker',marks{j},'MarkerIndices',1:2:numel(C.nu),'MarkerSize',3.5);
end
h(5)=xline(a,p.nu(1),':','Color',pal(4,:),'LineWidth',1.75,'Alpha',1);
set(a,'XScale','log','YScale','log'); xlim(a,[7e-5,1.55*p.nu(1)]);
limits=[3e-16,25]; ylim(a,limits);
powers=-12:4:0;
set(a,'YTick',10.^powers,'YTickLabel',compose('$10^{%d}$',powers),...
    'XTick',10.^(-4:-1),'XTickLabel',compose('$10^{%d}$',-4:-1));
le=lg(a,h(1:5),{'DR gap','Posterior','Prop. 12(iii)','Prior','$\nu_{\rm cert}$'},'southeast',2,7.1);
le.ItemTokenSize=[9 5]; shiftLegend(a,le,[.38 .02]); saveFig(f,out,names{4});

[f,a]=panel('Radius response','Radius multiplier','Mean offer shift ($10^{-3}$ p.u.)');
for j=1:2
    h(j)=plot(a,M.factor,1000*mean(M.xr(:,:,j)-M.baseline,2),st{j},'Color',pal(j,:),'Marker',marks{j},'MarkerSize',3.6);
end
h(3)=plot(a,M.factor,1000*mean(M.xf(:,:,1)-M.baseline,2),':','Color',reference,'LineWidth',1.7);
a.XTick=.6:.2:1.4; xlim(a,[.57 1.43]); ylim(a,[-.22 .12]); a.YTick=-.20:.10:.10;
lg(a,h(1:3),{'DR $\varepsilon$','DR $\rho$','Fixed proxy'},'southwest',1,8.2); saveFig(f,out,names{5});

[f,a]=panel('Original-game exploitability','Radius multiplier','Original DR gap ($10^{-6}$)');
for j=1:2
    h(j)=plot(a,M.factor,1e6*M.gr(:,j),'-','Color',pal(j,:),'Marker',marks{j},'MarkerSize',3.6);
    h(j+2)=plot(a,M.factor,1e6*M.gf(:,j),'--','Color',pal(j,:),'Marker',marks{j+2},'MarkerSize',3.6);
end
a.YAxis.Exponent=0; a.XTick=.6:.2:1.4; xlim(a,[.57 1.43]); ylim(a,[0 14.2]); a.YTick=0:4:12;
lg(a,h(1:4),{'DR $\varepsilon$','DR $\rho$','Fixed $\varepsilon$','Fixed $\rho$'},'north',2,7.9); saveFig(f,out,names{6});

K=Q.K; [f,a]=panel('Joint coverage statistic','Sample size $K$','$\max_i\,W_{2,i}/\varepsilon_i$');
h(1)=band(a,K,Q.ratioA,pal(1,:),'-','o'); h(2)=band(a,K,Q.ratioH,pal(2,:),'--','s');
h(3)=yline(a,1,':','Color',reference,'LineWidth',1.65,'Alpha',1);
a.YScale='log'; logK(a); ylim(a,[3.5e-3 1.55]); a.YTick=[1e-2 1e-1 1];
lg(a,h(1:3),{'Archive','Holdout','Threshold'},'southwest',1,7.9); saveFig(f,out,names{7});

[f,a]=panel('Held-out SNE exploitability','Sample size $K$','Held-out SNE gap ($10^{-4}$)');
h(1)=band(a,K,1e4*Q.gap,pal(1,:),'-','o');
h(2)=yline(a,1e4*Q.gapRef,'--','Color',reference,'LineWidth',1.65,'Alpha',1);
a.YAxis.Exponent=0; logK(a); ylim(a,[1.66 2.75]);
a.YTick=1.7:.2:2.7; a.YTickLabel=compose('%.1f',1.7:.2:2.7);
lg(a,h(1:2),{'Median and IQR','Fixed-$\nu$ limit'},'northeast',1,8.2); saveFig(f,out,names{8});

[f,a]=panel('Two equilibrium limits','Sample size $K$','Equilibrium distance (p.u.)');
h(1)=band(a,K,Q.errI,pal(1,:),'-','o'); h(2)=band(a,K,Q.errII,pal(2,:),'--','s');
sep=norm(Q.popRob-Q.popNom); h(3)=yline(a,sep,':','Color',reference,'LineWidth',1.65,'Alpha',1);
logK(a); a.YScale='log'; ylim(a,[5.2e-3 3.85e-2]);
yt=[.006 .010 .015 .025 .035]; a.YTick=yt; a.YTickLabel=compose('%.3f',yt);
lg(a,h(1:3),{'Fixed $\rho$','Shrinking $\rho$','Limit separation'},'southwest',1,8.0); saveFig(f,out,names{9});

for g=1:3
    files=fullfile(out,strcat(names(3*g-2:3*g),'.png'));
    tiles=cellfun(@imread,files,'UniformOutput',false); gutter=repmat(uint8(255),size(tiles{1},1),32,3);
    imwrite(cat(2,tiles{1},gutter,tiles{2},gutter,tiles{3}),fullfile(out,sprintf('preview_fig%d.png',g)),...
        'ResolutionUnit','meter','XResolution',23622,'YResolution',23622);
end
end

function addATInset(main,s,x,reg,dr,red)
% Resolve the Austrian offer and both equilibrium levels over the final time window.
window=[9 16]; take=s>=window(1) & s<=window(2); s=s(take); x=x(take);
extent=[min([x(:);reg;dr]),max([x(:);reg;dr])]; pad=.14*diff(extent);
zoom=axes('Parent',main.Parent,'Tag','atTail','Box','on','Color','w','TickDir','out',...
    'XColor','k','YColor','k','FontSize',7.6,'LineWidth',.7,'Layer','top');
positionATInset(main,zoom); hold(zoom,'on'); grid(zoom,'off');
plot(zoom,window,[reg reg],'--','Color',red,'LineWidth',1.2,'DisplayName','AT Reg. NE');
plot(zoom,window,[dr dr],':','Color',red,'LineWidth',1.3,'DisplayName','AT DRNE');
plot(zoom,s,x,'-s','Color',red,'LineWidth',1.25,'MarkerSize',2.9,...
    'MarkerIndices',nearIndices(s,[10 13 15.5]),'DisplayName','AT offer');
[levels,order]=sort([reg dr]); labels={sprintf('Reg. NE %.5f',reg),sprintf('DRNE %.5f',dr)};
set(zoom,'XLim',window,'XTick',window,'XTickLabel',{'9','16'},'YLim',extent+[-pad pad],...
    'YTick',levels,'YTickLabel',labels(order)); zoom.YAxis.Exponent=0;
text(zoom,.95,.08,'AT','Units','normalized','HorizontalAlignment','right',...
    'VerticalAlignment','bottom','FontSize',8.0,'Color',red,'Tag','atLabel');
main.Parent.CurrentAxes=main;
end

function positionATInset(main,zoom)
% Place the Austrian inset relative to the parent offer axes.
% Anchor in the empty upper-right portion of the main plotting rectangle.
p=main.Position; zoom.Units=main.Units;
zoom.Position=[p(1)+.50*p(3),p(2)+.66*p(4),.46*p(3),.30*p(4)];
end

function le=lg(a,handles,labels,loc,n,fs)
% Create a compact legend for a manuscript panel.
if nargin<6, fs=8.1; end
le=legend(a,handles,labels,'Location',loc,'NumColumns',n,...
    'FontName','Times New Roman','FontSize',fs,'TextColor','k',...
    'Box','off','Color','none','Interpreter','latex','AutoUpdate','off');
le.ItemTokenSize=[12 7];
end

function shiftLegend(a,le,relPos)
% Place a legend at a specified fractional offset within its axes.
% Position inside legend relative to main axes (x,y in [0,1] from bottom-left).
drawnow; au=a.Units; lu=le.Units; a.Units='centimeters'; le.Units='centimeters';
ap=a.Position; lp=le.Position;
lp(1)=ap(1)+relPos(1)*ap(3); lp(2)=ap(2)+relPos(2)*ap(4);
le.Position=lp; a.Units=au; le.Units=lu;
end

function idx=nearIndices(x,loc)
% Select distinct sample indices nearest to the displayed marker positions.
idx=zeros(size(loc)); for i=1:numel(loc), [~,idx(i)]=min(abs(x-loc(i))); end
idx=unique(idx);
end

function h=band(a,x,v,c,ls,m)
% Plot the cross-replication median and interquartile band.
q=quantile(v,[.25 .5 .75],1); shade(a,x,q(1,:),q(3,:),c);
h=plot(a,x,q(2,:),ls,'Color',c,'Marker',m,'MarkerSize',3.6);
end

function shade(a,x,low,high,c)
% Draw the interval between lower and upper curves.
x=x(:); low=low(:); high=high(:);
patch(a,[x;flipud(x)],[low;flipud(high)],c,'FaceAlpha',.18,'EdgeColor','none','HandleVisibility','off');
end

function logK(a)
% Set the sample-size axis for the Monte Carlo panels.
set(a,'XScale','log','XTick',[10 100 1000 10000]); xlim(a,[7 14500]);
end

function saveFig(f,folder,name)
% Write an editable figure, a vector EPS and a 600 dpi PNG.
drawnow; path=fullfile(folder,name);
saveEditableFigure(f,[path,'.fig']);
native=[tempname,'.pdf']; typeset=[tempname,'.pdf'];
clean=onCleanup(@() clearTemps({native,typeset}));
exportgraphics(f,native,'ContentType','vector','BackgroundColor','white');
embedPublicationFonts(native,typeset); renderPublicationPDF(typeset,[path,'.png'],'');
% PostScript has no alpha channel. Keep editable transparency in the FIG.
pp=findall(f,'Type','patch');
for j=1:numel(pp)
    alpha=pp(j).FaceAlpha; pp(j).FaceColor=alpha*pp(j).FaceColor+(1-alpha)*[1 1 1]; pp(j).FaceAlpha=1;
end
exportgraphics(f,native,'ContentType','vector','BackgroundColor','white');
embedPublicationFonts(native,typeset); renderPublicationPDF(typeset,'',[path,'.eps']); close(f);
end

function saveEditableFigure(paperFigure,filename)
% Save a resizable MATLAB editing canvas for the publication panel.
% The publication canvas is measured in cm. The editor uses native resize
% behaviour so the axes follow the window and the legend can be dragged.
editor=copyobj(paperFigure,groot);
closeEditor=onCleanup(@() close(editor));
editor.Units='normalized'; editor.Position=[.18 .16 .64 .68];
ax=findobj(editor,'Type','axes','Tag','mainPlot'); key=findobj(editor,'Type','legend');
% Preserve the legend's relative inside placement before resizing the axes.
ax.Units='centimeters'; key.Units='centimeters';
ap0=ax.Position; kp0=key.Position;
rel=[(kp0(1)-ap0(1))/ap0(3),(kp0(2)-ap0(2))/ap0(4)];
isManual=strcmp(key.Location,'none'); locName=key.Location;
ax.Units='normalized'; ax.Position=[.14 .15 .82 .80];
ax.FontSize=12; ax.XLabel.FontSize=14; ax.YLabel.FontSize=14;
ax.XColor='k'; ax.YColor='k'; grid(ax,'off');
set(findobj(ax,'Type','line','-not','Marker','none'),'MarkerSize',5.5);
key.Units='normalized'; key.FontSize=11; key.ItemTokenSize=[20 10]; key.TextColor='k';
if isManual
    drawnow; ap1=ax.Position; kp1=key.Position;
    kp1(1)=ap1(1)+rel(1)*ap1(3); kp1(2)=ap1(2)+rel(2)*ap1(4);
    key.Position=kp1;
else
    key.Location=locName;
end
editor.Visible='on'; drawnow;
zoom=findobj(editor,'Type','axes','Tag','atTail');
if ~isempty(zoom)
    positionATInset(ax,zoom); zoom.FontSize=10; zoom.XColor='k'; zoom.YColor='k'; grid(zoom,'off');
    set(findobj(zoom,'Tag','atLabel'),'FontSize',11);
    set(findobj(zoom,'Type','line','Marker','square'),'MarkerSize',4);
end
editor.CurrentAxes=ax; drawnow; savefig(editor,filename,'compact');
end

function clearTemps(files)
% Remove only the temporary files created for the current export or download.
for k=1:numel(files), if isfile(files{k}), delete(files{k}); end, end
end

function embedPublicationFonts(source,pdfPath)
% Embed the Times outlines and restore the physical panel dimensions.
% MATLAB's LaTeX engine encodes CM math in private character slots. Keep
% its glyph positions, identify those slots using MATLAB's shipped encoding
% tables and embed the actual Times New Roman outlines with a Unicode map.
import org.apache.pdfbox.pdmodel.*
import org.apache.pdfbox.pdmodel.font.*
import org.apache.pdfbox.cos.*
doc=PDDocument.load(java.io.File(source)); clos=onCleanup(@() doc.close());
resources=doc.getPage(0).getResources(); names=resources.getFontNames().iterator();
fonts=cell(1,3); files={'times.ttf','timesi.ttf','timesbd.ttf'};
glyphs=org.apache.pdfbox.pdmodel.font.encoding.GlyphList.getAdobeGlyphList();
while names.hasNext()
    name=names.next(); old=resources.getFont(name);
    family=regexprep(char(old.getName()),'^.*\+','');
    if ~startsWith(family,{'mwa_','mwb_'}), continue, end
    style=1+double(contains(family,'cmmi'))+2*double(contains(family,'cmbx'));
    if isempty(fonts{style})
        filename=timesFile(style,files{style});
        assert(isfile(filename),'Times New Roman font file is missing: %s',filename);
        stream=java.io.FileInputStream(filename);
        fonts{style}=PDType0Font.load(doc,stream,false); stream.close();
    end
    new=fonts{style}; ndesc=new.getDescendantFont();
    lookup=ndesc.getTrueTypeFont().getUnicodeCmapLookup();
    enc=fileread(fullfile(matlabroot,'sys','fonts','type1','cm','encodings',[family,'.enc']));
    map=regexp(enc,'(?m)^\s*(\d+) (\S+)\s*$','tokens'); slots=cell(256,1);
    for n=1:numel(map), slots{str2double(map{n}{1})+1}=map{n}{2}; end
    desc=old.getDescendantFont(); ng=desc.getTrueTypeFont().getNumberOfGlyphs();
    gids=zeros(2,ng,'uint8'); cm=cell(1,ng-1);
    for cid=1:ng-1
        code=double(char(old.toUnicode(cid))); ps=slots{code+1};
        ch=char(glyphs.toUnicode(ps));
        if strcmp(ps,'Delta'), ch=char(hex2dec('0394')); end
        assert(isscalar(ch),'Unsupported MATLAB LaTeX glyph %s.',ps);
        gid=lookup.getGlyphId(int32(ch)); assert(gid>0,'Missing Times glyph %s.',ps);
        gids(:,cid+1)=uint8([floor(double(gid)/256);mod(double(gid),256)]);
        cm{cid}=sprintf('<%04X> <%04X>',cid,double(ch));
    end
    dict=old.getCOSObject(); child=desc.getCOSObject();
    dict.setName(COSName.BASE_FONT,char(new.getName())); child.setName(COSName.BASE_FONT,char(new.getName()));
    child.setItem(COSName.FONT_DESC,ndesc.getFontDescriptor().getCOSObject());
    child.setItem(COSName.CID_TO_GID_MAP,pdfStream(doc,gids(:)));
    cMap=sprintf(['/CIDInit /ProcSet findresource begin\n12 dict begin\nbegincmap\n',...
        '/CIDSystemInfo << /Registry (Adobe) /Ordering (UCS) /Supplement 0 >> def\n',...
        '/CMapName /RegionalTimesUnicode def\n/CMapType 2 def\n1 begincodespacerange\n<0000> <FFFF>\nendcodespacerange\n',...
        '%d beginbfchar\n%s\nendbfchar\nendcmap\nCMapName currentdict /CMap defineresource pop\nend\nend\n'],ng-1,strjoin(cm,newline));
    dict.setItem(COSName.TO_UNICODE,pdfStream(doc,uint8(cMap)));
end
page=doc.getPage(0); box=page.getMediaBox(); width=6.6*72/2.54; height=4.9*72/2.54;
% Restore the physical panel canvas after exportgraphics trims unused margins.
left=box.getLowerLeftX()-(width-box.getWidth())/2; bottom=box.getLowerLeftY()-(height-box.getHeight())/2;
newBox=org.apache.pdfbox.pdmodel.common.PDRectangle(single(left),single(bottom),single(width),single(height));
page.setMediaBox(newBox); page.setCropBox(newBox);
doc.save(pdfPath);
end

function path=timesFile(style,winName)
% Locate a Times New Roman font in the system font directories.
styles={'Times New Roman.ttf','Times New Roman Italic.ttf','Times New Roman Bold.ttf'};
folders={getenv('DRTSPD_FONT_DIR')};
if ispc
    folders{end+1}=fullfile(getenv('WINDIR'),'Fonts');
elseif ismac
    folders=[folders,{fullfile(getenv('HOME'),'Library','Fonts'),...
        fullfile(filesep,'Library','Fonts'),fullfile(filesep,'Library','Fonts','Microsoft'),...
        fullfile(filesep,'System','Library','Fonts','Supplemental')}];
else
    folders{end+1}=fullfile(filesep,'usr','share','fonts','truetype','msttcorefonts');
end
for j=1:numel(folders)
    if isempty(folders{j}), continue, end
    names={winName,styles{style},strrep(styles{style},' ','_')};
    for k=1:numel(names)
        path=fullfile(folders{j},names{k}); if isfile(path), return, end
    end
end
error('Install Times New Roman for the publication exports.');
end

function obj=pdfStream(doc,bytes)
% Create a compressed PDF stream from a byte array.
s=org.apache.pdfbox.pdmodel.common.PDStream(doc);
stream=s.createOutputStream(org.apache.pdfbox.cos.COSName.FLATE_DECODE);
stream.write(typecast(bytes(:),'int8'),0,numel(bytes)); stream.close(); obj=s.getCOSObject();
end

function renderPublicationPDF(path,png,epsPath)
% Render the typeset panel to a 600 dpi raster or vector PostScript.
doc=org.apache.pdfbox.pdmodel.PDDocument.load(java.io.File(path)); closeDoc=onCleanup(@() doc.close());
r=org.apache.pdfbox.rendering.PDFRenderer(doc);
if ~isempty(png)
    bi=r.renderImageWithDPI(0,600,org.apache.pdfbox.rendering.ImageType.RGB);
    w=bi.getWidth(); h=bi.getHeight();
    rgb=typecast(bi.getRGB(0,0,w,h,[],0,w),'uint32');
    pixels=cat(3,reshape(uint8(bitand(bitshift(rgb,-16),255)),w,h)',...
        reshape(uint8(bitand(bitshift(rgb,-8),255)),w,h)',reshape(uint8(bitand(rgb,255)),w,h)');
    pageBox=doc.getPage(0).getCropBox();
    canvasWidth=round(double(pageBox.getWidth())*600/72);
    canvasHeight=round(double(pageBox.getHeight())*600/72);
    if w<canvasWidth, pixels(:,w+1:canvasWidth,:)=255; end
    if h<canvasHeight, pixels(h+1:canvasHeight,:,:)=255; end
    imwrite(pixels,png,'ResolutionUnit','meter','XResolution',23622,'YResolution',23622);
end
if ~isempty(epsPath)
    page=doc.getPage(0).getCropBox(); output=java.io.FileOutputStream(epsPath);
    closeStream=onCleanup(@() output.close());
    g=org.apache.xmlgraphics.java2d.ps.EPSDocumentGraphics2D(true);
    g.setGraphicContext(org.apache.xmlgraphics.java2d.GraphicContext());
    g.setupDocument(output,ceil(page.getWidth()),ceil(page.getHeight()));
    g.setBackground(java.awt.Color.WHITE); g.setColor(java.awt.Color.WHITE);
    g.fillRect(0,0,ceil(page.getWidth()),ceil(page.getHeight()));
    r.renderPageToGraphics(0,g,1,1); g.finish(); clear closeStream
    % EPS integer bounds enclose the page. Preserve the exact physical width
    % for LaTeX and other importers that use the high-resolution DSC box.
    hires=sprintf('%%%%HiResBoundingBox: 0 0 %.7f %.7f',double(page.getWidth()),double(page.getHeight()));
    epsText=regexprep(fileread(epsPath),'(?m)^(%%BoundingBox:[^\r\n]+)',['$1',newline,hires],'once');
    fid=fopen(epsPath,'wb'); assert(fid>0); closeEPS=onCleanup(@() fclose(fid));
    fwrite(fid,epsText,'char');
end
end

function checks=verifyResults(p,t,x,b,c,g,gd,A,D,S,C,M,Q,orig)
% Check the numerical inequalities and margins underlying Sections 3 to 6.
% A positive margin has the same orientation in every row of the audit.
rows=cell(0,5); tolValue=1.5e-8;
add('Assump. 4(i)','min a',min(p.a),min(p.a),true);
add('Assump. 4(ii)','max Hessian norm bound',max(p.lJ),min(p.lJ-p.a),true);
add('Thm. 8 / Prop. 9(ii)','original NE, upper DR gap',max(gd.high),tolValue-max(gd.high),false);
add('Thm. 8','maximum global primal-dual width',max([g.pd gd.pd M.pd(:)']),tolValue-max([g.pd gd.pd M.pd(:)']),false);
add('Prop. 9(i)','measured unilateral cost slope',max(A.lipCost),min(p.lphi-A.lipCost),false);
dual=cell2mat(cellfun(@(s)s.l,orig,'UniformOutput',false));
v=min(p.untruncated-dual,[],'all'); add('Prop. 9(iii)','unrestricted optimal multiplier margin',v,v,false);
add('Prop. 9(iii), (9)','box above transport upper threshold',min(p.hi-p.untruncated,[],'all'),min(p.hi-max(p.lo,p.untruncated),[],'all'),false);
add('Lem. 10','min eig M',min(t.mineigM),min(t.mineigM),true);
add('Lem. 11','Danskin difference error',max(A.danskin),2e-8-max(A.danskin),false);
add('Prop. 12(i)','max regularized cost increment',max(A.delta),min([A.delta,c.pri-A.delta]),false);
add('Prop. 12(ii)','max posterior',max(c.post),min(c.perPlayer-g.high),false);
add('Prop. 12(iii)','minimum dual floor clearance',min(c.lower,[],'all'),min(c.lower,[],'all'),true);
add('Prop. 12(iii)','interior linear bound minus posterior',min(c.linear-c.post),min(c.linear-c.post),false);
add('Prop. 12, small weights','min scan floor clearance',min(C.minInterior),min(C.minInterior),true);
add('Prop. 12, all weights','posterior minus certified gap',min(C.post-C.interval(:,2)'),min(C.post-C.interval(:,2)'),false);
add('Lem. 14(i)','min W monotonicity quotient',min(A.secant),min(A.secant)-t.muq,false);
add('Lem. 14(i,ii)','max W operator secant',max(A.lipQ),min(t.lqq-A.lipQ),false);
add('Lem. 14(ii)','max saddle-map secant',max(A.hSecant),min(t.lxq./min(p.nu,p.muz)-A.hSecant),false);
add('Assump. 15 / Prop. 24','uniform mu_F',t.muF,t.muF,true);
add('Thm. 16','max fixed-point residual',max([A.pseudo D.fixedPoint]),1e-9-max([A.pseudo D.fixedPoint]),false);
add('Lem. 17','maximum state-box violation',D.invariance,1e-10-D.invariance,false);
add('Thm. 18','gamma / gamma_min',t.gamma/t.gammaMin,t.gamma/t.gammaMin-1,true);
add('Thm. 18','min eig Q_gamma',t.mug,t.mug,true);
add('Thm. 18','alpha / alpha_max',t.alpha/t.alphaMax,1-t.alpha/t.alphaMax,true);
add('Thm. 18','beta / beta_max',t.beta/t.betaMax,1-t.beta/t.betaMax,true);
add('Thm. 18','tau / tau_max',t.tau/t.tauMax,1-t.tau/t.tauMax,true);
add('Thm. 18','min eig Theta_tau',t.thetaMin,t.thetaMin,true);
add('Thm. 18','max full error / envelope',max(D.full./D.bound,[],'all'),1-max(D.full./D.bound,[],'all'),false);
add('Thm. 18','prefactor c1',t.c1,t.c1,true);
add('Thm. 18','decay rate c2',t.c2,t.c2,true);
add('Cor. 20','min envelope minus upper DR gap',min(C.omega-C.trajUpper,[],'all'),min(C.omega-C.trajUpper,[],'all'),false);
add('Assump. 21','rho / rho_star',min(p.rho./(p.shift*sqrt(p.pActive))),min(p.rho-p.shift*sqrt(p.pActive)),true);
add('Lem. 22, DKW','event mismatch count',nnz(Q.hit~=(Q.ratioA<=1)),-nnz(Q.hit~=(Q.ratioA<=1)),false);
add('Lem. 23(i,ii)','eight population comparison margins',min(C.lemma23Margin,[],'all'),min(C.lemma23Margin,[],'all'),false);
add('Thm. 25','min fixed-design uniform mu_F',min(Q.muF),min(Q.muF),true);
add('Thm. 25','archive SNE bound minus gap, all repeats',min(Q.terminalMargin,[],'all'),min(Q.terminalMargin,[],'all'),false);
v=min(Q.largeCheck.sneEnvelope-Q.largeCheck.archiveGap,[],'all');
add('Thm. 25','DKW-calibrated full-state trajectory margin',v,v,false);
add('Thm. 26(i)','all-prefix strategic floor surplus in distance',min(Q.limitMargin.yLower),min(Q.limitMargin.yLower),true);
add('Thm. 26(i)','unconstrained population transport box clearance',min(Q.limitMargin.box),min(Q.limitMargin.box),true);
add('Thm. 26(i,ii)','one minus BR contraction factor',Q.limitMargin.contraction,Q.limitMargin.contraction,true);
add('Thm. 26(i)','minimum sampled strategic floor clearance',min(Q.innerMargin,[],'all'),min(Q.innerMargin,[],'all'),true);
add('Market kernel','minimum second eigenvalue of active displacements',min(A.displacementEigen),min(A.displacementEigen),true);
tolerance=5e-4; v=max([D.directQ D.refineQ D.directX D.refineX]); add('Fig. 1','ode45 / half-step disagreement',v,tolerance-v,false);
add('Fig. 1 (dual margin)','minimum dual margin over three paths',min(D.lambdaFace(:,1,:),[],'all'),min(D.lambdaFace(:,1,:),[],'all'),true);
add('Fig. 1c','end error of Euclidean / weighted at K=5000',S.error(end,end,2)/S.error(end,end,1),S.error(end,end,2)-S.error(end,end,1),true);
add('Fig. 1, cold start','terminal offer error',D.cold.terminalError,1e-6-D.cold.terminalError,false);
use=M.factor~=1; adv=M.fixedLow(use,:)-M.regHigh(use,:);
add('Table 2','minimum joint-product premium',min(M.gain),min(M.gain)-2*tolValue,true);
add('Fig. 2b','minimum sweep clearance, both box faces',min([M.lower(:);M.upper(:)]),min([M.lower(:);M.upper(:)]),true);
shift=squeeze(mean(M.xr(end,:,:)-M.xr(1,:,:),2));
add('Fig. 2b','strategic end-to-end offer response',abs(shift(2)),abs(shift(2))-1e-4,true);
v=-max(diff(squeeze(mean(M.xr,2)),1,1),[],'all'); add('Fig. 2b','smallest adjacent offer decrease',v,v,true);
add('Fig. 2c','min fixed lower minus adapting upper, off calibration',min(adv,[],'all'),min(adv,[],'all'),true);
add('Fig. 2c','fixed offer drift',max(abs(M.xf-x),[],'all'),1e-9-max(abs(M.xf-x),[],'all'),false);
v=min(Q.floorProof(1,:)); add('Thm. 25 (decomposition)','K=10 analytic floor slack',v,v,true);
v=min(Q.allFloorI(:,1)); add('Thm. 25 (decomposition)','K=10 empirical floor clearance',v,v,true);
v=-max(diff(Q.globalTotal)); add('Thm. 25 (decomposition)','smallest decrease, simultaneous certificate',v,v,true);
v=-max(diff(Q.globalParts(:,1))); add('Thm. 25 (decomposition)','smallest decrease, prior DR term',v,v,true);
v=-max(diff(median(Q.gap))); add('Fig. 3b','smallest adjacent median decrease',v,v,true);
iwidth=iqr(Q.gap,1); add('Fig. 3b','last / first IQR',iwidth(end)/iwidth(1),iwidth(1)-iwidth(end),true);
v=norm(Q.popRob-Q.popNom); add('Fig. 3c','population separation',v,v-.01,true);
add('K=10000 ODE','terminal offer error',Q.largeCheck.finalError,1e-6-Q.largeCheck.finalError,false);
ratio=cell2mat(cellfun(@(s)s.r,b,'UniformOutput',false))./[p.eps;p.rho];
add('Operating budgets','maximum relative RMS discrepancy',max(abs(ratio-1),[],'all'),.12-max(abs(ratio-1),[],'all'),true);
checks=cell2table(rows,'VariableNames',{'item','quantity','value','margin','pass'});
if ~all(checks.pass)
    disp(checks(~checks.pass,:)); error('Numerical audit failed.');
end
    function add(item,quantity,value,margin,strict)
        if strict, ok=isfinite(margin)&&margin>0; else, ok=isfinite(margin)&&margin>=-2e-13; end
        rows(end+1,:)={item,quantity,value,margin,ok};
    end
end

function [raw,cleanup]=officialRaw(root)
% Locate the optional raw OPSD table or obtain the versioned official download.
cleanup=[]; raw=getenv('DRTSPD_OPSD_RAW');
if ~isempty(raw), assert(isfile(raw),'DRTSPD_OPSD_RAW file is missing.'); return, end
candidates={fullfile(root,'time_series_60min_singleindex.csv')};
for k=1:numel(candidates)
    if isfile(candidates{k}), raw=candidates{k}; return, end
end
raw=[tempname,'.csv']; cleanup=onCleanup(@() clearTemps({raw}));
websave(raw,'https://data.open-power-system-data.org/time_series/2020-10-06/time_series_60min_singleindex.csv',weboptions('Timeout',240));
end

function [f,a]=panel(name,x,y)
% Create the publication axes with fixed margins and Times typography.
f=figure('Name',name,'NumberTitle','off','Visible','off','Color','w','Units','centimeters','Position',[1 1 6.6 4.9],...
    'DefaultAxesFontName','Times New Roman','DefaultTextFontName','Times New Roman',...
    'DefaultTextInterpreter','latex','DefaultLegendInterpreter','latex','DefaultAxesTickLabelInterpreter','latex',...
    'DefaultLineLineWidth',1.65,'DefaultAxesFontSize',8.8);
a=axes('Parent',f,'Tag','mainPlot','Units','centimeters','Position',[1.36 0.98 5.02 3.72]); hold(a,'on'); grid(a,'off');
set(a,'Box','on','XColor','k','YColor','k','LineWidth',.75,'TickDir','out','XMinorGrid','off','YMinorGrid','off');
xlabel(a,x,'FontSize',9.8,'Color','k'); ylabel(a,y,'FontSize',9.8,'Color','k');
end

function a=sourceAudit(raw,T,p)
% Independently reconstruct every processed field and check the archive cutoff.
% Reconstruct every exported field independently, using a calendar cutoff for fitting.
cs=p.regions; F=strcat(cs,'_load_forecast_entsoe_transparency');
D=strcat(cs,'_load_actual_entsoe_transparency'); S=strcat(cs,'_solar_generation_actual');
W=strcat(cs,'_wind_generation_actual'); W{2}='AT_wind_onshore_generation_actual'; W{3}='FR_wind_onshore_generation_actual';
opts=detectImportOptions(raw,'VariableNamingRule','preserve'); opts.SelectedVariableNames=[{'utc_timestamp'},F,D,W,S];
opts=setvartype(opts,'utc_timestamp','string'); R=readtable(raw,opts);
a.rawRows=height(R); Z=R{:,F}; valid=R.utc_timestamp>="2015-01-01T00:00:00Z" & all(isfinite(Z)&Z>0,2);
R=R(valid,:); stamps=R.utc_timestamp;
assert(isequal(stamps,T.utc_timestamp) && height(T)==50350,'Archive hours differ from raw OPSD.');
train=stamps<="2018-06-19T14:00:00Z"; a.nTrain=nnz(train); a.nHold=nnz(~train);
assert(a.nTrain==30350 && a.nHold==20000 && isequal(train,(1:height(T))'<=a.nTrain));
ts=datetime(stamps,'InputFormat',"yyyy-MM-dd'T'HH:mm:ss'Z'",'TimeZone','UTC');
gaps=hours(diff(ts)); assert(all(gaps>=1 & gaps==round(gaps)) && all(isfinite(T{:,2:end}),'all'));
a.missingHours=sum(gaps-1); a.gapCount=nnz(gaps>1); a.holdFit=zeros(1,5); caps=[80000 13000 100000 15000 24000];
hr=hour(ts); a.climate=zeros(24,5); a.nClimate=zeros(24,5);
for i=1:numel(cs)
    pred=R{:,F{i}}; actual=R{:,D{i}}; wind=R{:,W{i}}; solar=R{:,S{i}};
    renewable=wind+solar; fit=train & isfinite(wind)&wind>=0 & isfinite(solar)&solar>=0;
    for h=0:23
        take=fit & hr==h; a.nClimate(h+1,i)=sum(take);
        a.climate(h+1,i)=mean(renewable(take));
    end
    ok=fit & actual>0 & isfinite(actual); a.nShare(i)=sum(ok);
    a.holdFit(i)=nnz((ok|fit)&~train);
    climate=a.climate(hr+1,i); xi=.62+.88*(pred-climate)/caps(i);
    share=quantile(renewable(ok)./actual(ok),.9); a.shareP90(i)=share;
    obs=T{:,strcat({'load_MW_','renew_clim_MW_','xi_','wind_solar_share_p90_'},cs{i})};
    a.errors(i,:)=max(abs(obs-[pred climate xi repmat(share,height(T),1)]),[],1);
end
assert(all(a.nClimate>0,'all') && all(a.holdFit==0));
assert(all(a.errors<[1e-7 1e-7 1e-12 1e-12],'all'),'Processed fields disagree with independently rebuilt OPSD.');
end

function A=assumptionAudit(T,p,t,samples,idx,Q)
% Check support, analytic constants, sampling and limit hypotheses against the data.
X=T{:,strcat('xi_',p.regions)}; n=size(X,1)-20000; train=X(1:n,:);
assert(height(T)==50350 && all(isfinite(T{:,2:end}),'all'));
assert(all(diff(datetime(T.utc_timestamp,'InputFormat',"yyyy-MM-dd'T'HH:mm:ss'Z'",'TimeZone','UTC'))>seconds(0)));
A.clearance=[min(X)-p.L;p.U-max(X)]; assert(all(A.clearance>0,'all') && all(p.L>0));
A.train=[min(train);max(train);mean(train);std(train)]; H=X(n+1:end,:); A.hold=[min(H);max(H);mean(H);std(H)];
assert(isequal(p.threshold,median(train)) && isequal(p.meanLoad,mean(train)));
offer=p.price./p.a; stress=mean(train)-p.operatingEps;
for i=1:5
    assert(isequal(samples{i},train(idx{i},i)));
    gy=p.c(i)*offer(i)+[-1 1]*p.h(i)*stress(i)^2;
    v=offer(p.jj(i,:))+p.rho(i)*gy/norm(gy);
    anchor=[(p.e(i)+p.r(i)*offer(i)-2*p.h(i)*stress(i)*diff(v))/(2*p.operatingEps(i));norm(gy)/(2*p.rho(i))];
    A.anchorError(i)=norm(p.anchor(:,i)-anchor,inf);
end
assert(isequal(p.anchor,p.posted) && max(A.anchorError)<1e-13 && all(Q.index>=1 & Q.index<=n,'all'));
span=p.xhi-p.xlo; D=p.U-p.L; opp=2*span;
bx=max(abs([p.a*p.xlo-p.price-p.r.*p.U+2*p.c*p.xlo;p.a*p.xhi-p.price-p.r.*p.L+2*p.c*p.xhi]));
lz=max(abs([-p.e-p.r*p.xhi-2*p.h.*p.U*span;-p.e-p.r*p.xlo+2*p.h.*p.U*span]));
ly=sqrt(2)*hypot(p.c*p.xhi,p.h.*p.U.^2);
A.gradientError=max(abs([bx-p.Bx;lz-p.lz;ly-p.ly]),[],1);
for i=1:5
    a=p.a(i); r=p.r(i); c=p.c(i); h=p.h(i); exact=0;
    for z=[p.L(i),p.U(i)]
        for d=[-span span]
            H=[a -r c c;-r 2*h*d -2*h*z 2*h*z;c -2*h*z 0 0;c 2*h*z 0 0];
            exact=max(exact,norm(H,2));
        end
    end
    A.hess(i)=exact;
end
A.box=p.hi-max(p.lo,[lz./(2*p.eps);ly./(2*p.rho)]);
assert(max(A.gradientError)<2e-13 && all(p.lJ>=A.hess-1e-13) && all(A.box>=-1e-14,'all'));
mu=min(p.muz,p.nu); lxq=sqrt(p.lJ.^2+4*p.hi(2,:).^2+4*opp^2);
lqq=max(p.nu,p.lJ+2*max(p.hi))+2*max(D,opp); A.lh=lxq./mu;
cross=(p.Lxy+p.Lxz.*p.Lzy./min(p.nu,2*p.lo(1,:)-p.Lzz)).*...
    (2*hypot(p.hi(2,:),min(opp,p.ly./(2*p.lo(2,:))))./mu);
muF=min(p.a)-sqrt(numel(p.a)-1)*max(cross);
assert(max(abs([t.lxq-lxq,t.lqq-lqq,t.lh-max(A.lh),t.muF-muF,t.muq-min(mu)]))<1e-12 && muF>0);
A.specMargin=zeros(1,5);
for i=1:5
    mat=diag(2*p.lo(:,i)-[p.Lzz(i);0]-p.muz)-[0 p.Lzy(i);p.Lzy(i) 0];
    A.specMargin(i)=min(eig(mat));
end
assert(min(A.specMargin)>0 && max(abs(A.specMargin-t.mineigM))<1e-12);
spec=sort(eig(p.lap)); lf=norm(p.lJ.*(1+A.lh)); lt=max(p.lJ)*(1+max(A.lh));
gmin=(lt+(lf+lt)^2/(4*muF))/spec(2);
Qgain=[muF/5,-(lf+lt)/(2*sqrt(5));-(lf+lt)/(2*sqrt(5)),t.gamma*spec(2)-lt];
mg=min(eig(Qgain)); lx=lt+t.gamma*spec(end); am=2*mg/lx^2; bm=2*min(mu)/max(lqq)^2;
dx=t.alpha*(2*mg-t.alpha*lx^2); dx=dx/(1+sqrt(1-dx));
dq=t.beta*(2*min(mu)-t.beta*max(lqq)^2); dq=dq/(1+sqrt(1-dq));
tm=dx*dq/(2*t.alpha*max(A.lh)*max(p.lJ)); b=t.alpha*max(p.lJ)/(max(A.lh)*(2-dx));
theta=[dx,-t.alpha*max(p.lJ);-t.alpha*max(p.lJ),b*(dq/t.tau-t.alpha*max(A.lh)*max(p.lJ))];
A.theta=min(eig(theta)); A.ratios=[t.gamma/gmin,t.alpha/am,t.beta/bm,t.tau/tm];
assert(all(A.ratios>0) && A.ratios(1)>1 && all(A.ratios(2:end)<1) && mg>0 && A.theta>0);
assert(max(abs([mg/t.mug,A.theta/t.thetaMin,tm/t.tauMax]-1))<1e-8);
% At the box centre all signed atoms fit. The shock changes their probabilities.
active=p.pActive; A.rhoStar=sqrt(active)*p.shift;
A.kernelEig=(active-active^2*(2*.8-1)^2)*p.shift.^2/2;
% Pick an atom pointing into the box in both coordinates and another pointing
% inward in the first coordinate and oppositely in the second. After projection
% their determinant is at least (.6*shift)^2, and both norms are at most shift.
A.kernelUniform=(1-active)*(.2*active/2)*(.6^4/2)*p.shift.^2;
assert(all(A.kernelUniform>0) && all(.8*p.shift<span/2) && all(A.kernelEig>0) && all(p.rho>=A.rhoStar));
dk=(log(2/.01)./(2*Q.K(:))).^.25.*D;
assert(max(abs(Q.eps-dk),[],'all')<1e-14 && max(abs(Q.dkw-dk),[],'all')<1e-14);
assert(isequal(Q.hit,Q.ratioA<=1) && isequal(Q.hitHO,Q.ratioH<=1));
nu=10./Q.K(:); shrink=(10./Q.K(:)).^.25.*p.rho;
A.decay=[max(nu.*max(1.25*p.anchor(1,:),p.lz./(2*dk)).^2,[],2),...
    nu.*max(p.hi(2,:).^2),max(nu.*max(1.25*p.anchor(2,:),p.ly./(2*shrink)).^2,[],2)];
assert(all(abs(nu-Q.nuSeq(:))<1e-14) && max(abs(shrink-Q.rhoSeq),[],'all')<1e-14);
assert(max(abs(A.decay(:,[1 3])-[Q.nuHighX(:) Q.nuHighY(:)]),[],'all')<1e-12);
assert(all(Q.limitMargin.yLower>0) && all(Q.limitMargin.box>0) && Q.limitMargin.contraction>0);
end

function [delta,cost]=ambiguityTable(root,M,cs)
% Write Table 2 with offer and common-profile cost shifts in thousandths.
assert(isequal(M.names,{'joint','product','exogenous','nominal'}) && norm(M.common-M.x(4,:),inf)<1e-12);
delta=1000*diff(flipud(M.x)); cost=diff(flipud(M.commonCost));
assert(max(abs(cost(3,:)-M.gain))<1e-14);
fid=fopen(fullfile(root,'table_ambiguity_comparison.tex'),'w','n','UTF-8'); assert(fid>0);
clean=onCleanup(@() fclose(fid));
line=@(s) fprintf(fid,'%s\n',s);
line('\begin{table}[t]'); line('\centering');
line('\caption{Incremental effects across ambiguity models, with worst-case costs evaluated at the common SAA equilibrium.}');
line('\label{tab:ambiguity-comparison}');
line('\footnotesize\renewcommand{\arraystretch}{1.05}\setlength{\tabcolsep}{0pt}');
line('\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrrrr@{}}\toprule');
line(['Comparison & ',strjoin(cs,' & '),' \\ \midrule']);
rows={'Exog.\,$-$\,SAA','Prod.\,$-$\,Exog.','Joint\,$-$\,Prod.'};
for block=1:2
    if block==1
        line('\multicolumn{6}{@{}l@{}}{\makebox[0pt][l]{\textit{Equilibrium offer shift $\Delta x_i$, in $10^{-3}$ p.u.}}} \\');
        values=delta; fmt=' & $%+.3f$';
    else
        line('\midrule\multicolumn{6}{@{}l@{}}{\makebox[0pt][l]{\textit{Worst-case cost increase $\Delta\Phi_i$, in $10^{-3}$ settlement units}}} \\');
        values=1000*cost; fmt=' & $%.3f$';
    end
    for j=1:3, fprintf(fid,'%s',rows{j}); fprintf(fid,fmt,values(j,:)); line(' \\'); end
end
line('\bottomrule\end{tabular*}'); line('\end{table}');
end

function anchors=manuscriptAnchors(p,t,K,x,xd,c,g,S,C,M,Q,delta,cost,src)
% Check the published settings, rounded measurements and conservative lower bounds.
assert(isequal(p.regions,{'DE','AT','FR','BE','NL'}) && ...
    isequal(p.L,[.46 .60 .61 .69 .50]) && isequal(p.U,[1.40 1.42 1.50 1.42 1.43]));
assert(isequal(p.a,[2 2.1 2 2.1 2]) && isequal(p.price,[.92 1 .96 1.04 .94]));
assert(p.xlo==.30 && p.xhi==.65 && all(p.e==.50 & p.r==.08 & p.c==.12 & p.h==.018));
assert(all(p.eps==.16 & p.rho==.09 & p.nu==.65) && p.muz==.65 && ...
    all(p.lo(1,:)==.92 & p.lo(2,:)==.36));
assert(isequal(p.A,[zeros(2) ones(2,3);ones(3,2) zeros(3)]) && ...
    isequal(p.jj,[2 3;1 4;4 1;5 2;3 1]));
assert(src.nTrain==30350 && src.nHold==20000 && isequal(K,[20 50 120 300 800]));
assert(isequal(S.K,[20 100 500 2000 5000]) && Q.R==80 && Q.statNu==1 && ...
    isequal(Q.K,[10 30 100 300 1000 3000 10000]) && isequal(M.factor([1 end]),[.6 1.4]));
% Each entry gives the unrounded result and the interval implied by the printed precision.
w=100*S.error(end,:,1); e=100*S.error(end,:,2);
names={'Table 1: Hessian upper bound';'Table 1: minimum LMI eigenvalue'; ...
    'Table 1: baseline monotonicity';'Table 1: minimum fixed-design monotonicity'; ...
    'Table 1: consensus gain';'Table 1: slow gain';'Table 1: fast gain'; ...
    'Table 1: time scale';'Table 1: decay rate';'Table 1: execution RMS radius'; ...
    'Fig. 1a: maximum regional offer distance';'Fig. 1c: smallest weighted error (%)'; ...
    'Fig. 1c: largest weighted error (%)';'Fig. 1c: smallest Euclidean error (%)'; ...
    'Fig. 1c: largest Euclidean error (%)';'Fig. 1c: ratio at K=5000'; ...
    'Fig. 2a: original DR gap';'Fig. 2a: posterior certificate';'Fig. 2a: prior certificate'; ...
    'Fig. 2a: posterior slope';'Fig. 2a: DR-gap slope';'Fig. 3b: first holdout median'; ...
    'Fig. 3b: last holdout median';'Fig. 3b: fixed-weight holdout limit';'Fig. 3c: limit separation'};
actual=[max(p.lJ);min(t.mineigM);t.muF;min(Q.muF);t.gamma;t.alpha;t.beta;t.tau;t.c2; ...
    sqrt(p.pActive)*p.shift(1);norm(x-xd,inf);min(w);max(w);min(e);max(e);e(end)/w(end); ...
    max(g.point);max(c.post);max(c.pri);C.slopePost;C.slopeGap; ...
    median(Q.gap(:,1));median(Q.gap(:,end));Q.gapRef;norm(Q.popRob-Q.popNom)];
printed=[2.12;.064;1.215;1.229;210.43;7.361e-8;9.950e-3;3.6e-6;1.53e-9;.0857; ...
    3.38e-4;.42;.42;51.1;105.3;253;1.43e-7;6.82e-4;.517;.989;1.979; ...
    2.489e-4;1.744e-4;1.730e-4;.0140];
halfUnit=[0;0;0;0;.005;5e-12;5e-7;5e-8;5e-12;5e-5;5e-7;.005;.005;.05;.05;.5; ...
    5e-10;5e-7;.0005;.0005;.0005;5e-8;5e-8;5e-8;.00005];
lo=printed-halfUnit; hi=printed+halfUnit;
lo(1)=-inf; hi(2:4)=inf;
% Table 2 reports both signed shifts in thousandths at three decimal places.
bidPrinted=[-5.729 -5.456 -5.729 -5.457 -5.713;-6.578 -6.315 -6.608 -6.208 -6.561; ...
    .013 .006 .013 .006 .008];
costPrinted=[85.692 85.697 86.193 86.201 85.976;7.068 7.276 7.361 7.766 7.253; ...
    .013 .007 .014 .008 .009];
pairs={'Exog.-SAA','Prod.-Exog.','Joint-Prod.'};
for j=1:3
    for i=1:5
        pair=sprintf('Table 2: %s %s',p.regions{i},pairs{j});
        names(end+1:end+2,1)={[pair ' offer'];[pair ' cost']};
        actual(end+1:end+2,1)=[delta(j,i);1000*cost(j,i)];
        target=[bidPrinted(j,i);costPrinted(j,i)];
        lo(end+1:end+2,1)=target-.0005; hi(end+1:end+2,1)=target+.0005;
    end
end
pass=isfinite(actual) & actual>=lo & actual<=hi;
anchors=table(names,actual,lo,hi,pass);
if ~all(pass), disp(anchors(~pass,:)); error('Published numerical anchors differ.'); end
end

function writeReport(root,p,t,src,A,checks,anchors,Q)
% Write Table 1, the full numerical checks and data-provenance evidence in Markdown.
fid=fopen(fullfile(root,'simulation_report.md'),'w','n','UTF-8'); assert(fid>0);
cleanup=onCleanup(@() fclose(fid));
fprintf(fid,'# Numerical verification\n\n');
fprintf(fid,'MATLAB %s. Mersenne Twister seed 20261124. ',version('-release'));
fprintf(fid,'%d/%d numerical checks and %d/%d published values passed.\n\n', ...
    nnz(checks.pass),height(checks),nnz(anchors.pass),height(anchors));
fprintf(fid,'## Table 1 and manuscript values\n\n');
fprintf(fid,'Full precision is retained in the MAT file. Limits below use the precision or the inequality printed in the paper. ');
fprintf(fid,'Table 2 uses thousandths for both quantities. The Fig. 1a distance is the maximum absolute regional difference.\n\n');
fprintf(fid,'| Quantity | Computed | Accepted lower | Accepted upper |\n|---|---:|---:|---:|\n');
for j=1:height(anchors)
    fprintf(fid,'| %s | %.12g | %.12g | %.12g |\n',anchors.names{j},anchors.actual(j),anchors.lo(j),anchors.hi(j));
end
fprintf(fid,'\nThe gain thresholds are gamma > %.12g, alpha < %.12g, beta < %.12g and tau < %.12g. ', ...
    t.gammaMin,t.alphaMax,t.betaMax,t.tauMax);
fprintf(fid,'The minimum eigenvalues of the two gain matrices are %.12g and %.12g.\n\n',t.mug,t.thetaMin);
fprintf(fid,'## Data and sampling\n\n');
a=src.rawAudit;
fprintf(fid,'OPSD 2020-10-06 supplied %d common forecast hours, with %d archive hours and %d holdout hours. ', ...
    a.nTrain+a.nHold,a.nTrain,a.nHold);
fprintf(fid,'There are %d gaps comprising %d missing clock hours. The maximum number of holdout rows entering any fitted climatology is %d. ', ...
    a.gapCount,a.missingHours,max(a.holdFit));
fprintf(fid,'The maximum reconstruction errors in forecast (MW), climatology (MW), normalized demand and renewable share are %.4g, %.4g, %.4g and %.4g.\n\n',max(a.errors,[],1));
fprintf(fid,'| Region | Support | Observed range | Archive median | Kernel RMS bound |\n|---|---:|---:|---:|---:|\n');
for i=1:numel(p.regions)
    fprintf(fid,'| %s | [%.2f, %.2f] | [%.10g, %.10g] | %.10g | %.10g |\n', ...
        p.regions{i},p.L(i),p.U(i),p.L(i)+A.clearance(1,i),p.U(i)-A.clearance(2,i),p.threshold(i),A.rhoStar(i));
end
fprintf(fid,'\nAcross %d independent replications the joint archive coverage ranged from %.3f to %.3f. ',Q.R,min(Q.cover),max(Q.cover));
fprintf(fid,'The chronological holdout has its own empirical distribution. Its median SNE gaps run from %.12g to %.12g.\n\n',median(Q.gap(:,1)),median(Q.gap(:,end)));
fprintf(fid,'Raw SHA-256 is \x60%s\x60. Processed SHA-256 is \x60%s\x60.\n\n',src.rawSHA256,src.archiveSHA256);
fprintf(fid,'## Numerical checks\n\n| Item | Quantity | Value | Signed margin | Result |\n|---|---|---:|---:|---|\n');
for j=1:height(checks)
    fprintf(fid,'| %s | %s | %.12g | %.12g | PASS |\n',checks.item{j},checks.quantity{j},checks.value(j),checks.margin(j));
end
end
