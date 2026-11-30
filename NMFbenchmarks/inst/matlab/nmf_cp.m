function [A,C,D,iter]=nmf_cp(Y,A,C,D,maxiter)
% Nonnegative CP control. Each block takes three cyclic NNLS coordinate sweeps.
[m,n,N]=size(Y); r=size(A,2); normY=sum(Y(:).^2); previous=Inf;
for iter=1:maxiter
    M=zeros(m,r); G=zeros(r);
    for k=1:N, V=C.*D(k,:); M=M+Y(:,:,k)*V; G=G+V'*V; end
    A=block(A,M,G);
    M=zeros(n,r); G=zeros(r);
    for k=1:N, V=A.*D(k,:); M=M+Y(:,:,k)'*V; G=G+V'*V; end
    C=block(C,M,G);
    M=zeros(N,r); G=(A'*A).*(C'*C);
    for k=1:N, M(k,:)=sum(A.*(Y(:,:,k)*C),1); end
    D=block(D,M,G);
    rss=normY-2*sum(D.*M,'all')+sum((D*G).*D,'all');
    assert(rss<=previous+normY*1e-11);
    an=max(vecnorm(A),eps); cn=max(vecnorm(C),eps);
    A=A./an; C=C./cn; D=D.*(an.*cn);
    if iter>1 && previous-rss<=max(0,rss)*1e-7, break, end
    previous=rss;
end
end

function X=block(X,M,G)
for pass=1:3
    for j=1:size(X,2)
        if G(j,j)>0, X(:,j)=max(0,X(:,j)+(M(:,j)-X*G(:,j))/G(j,j)); end
    end
end
end
