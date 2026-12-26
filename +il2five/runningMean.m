function R = runningMean(time,A)
%RUNNINGMEAN Pathwise continuous-time averages at saved times.
assert(size(A,2)==numel(time),'A must have one column per saved time.');
R=cumtrapz(time,A,2);
positive=time>0;
R(:,positive)=R(:,positive)./time(positive);
R(:,~positive)=A(:,~positive);
end
