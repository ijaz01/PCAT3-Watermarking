function varargout = haar_dwt2(action, varargin)
%HAAR_DWT2  One-level orthonormal 2-D Haar DWT (replacement for DWT2/IDWT2, no toolbox).
%   [LL, HL, LH, HH] = HAAR_DWT2('forward', X)       X with even dimensions
%   X = HAAR_DWT2('inverse', LL, HL, LH, HH)
%   Rows then columns: a = (x1 + x2)/sqrt(2), d = (x1 - x2)/sqrt(2).
switch lower(action)
    case 'forward'
        X = double(varargin{1});
        a = (X(:,1:2:end) + X(:,2:2:end))/sqrt(2); d = (X(:,1:2:end) - X(:,2:2:end))/sqrt(2);
        LL = (a(1:2:end,:) + a(2:2:end,:))/sqrt(2); LH = (a(1:2:end,:) - a(2:2:end,:))/sqrt(2);
        HL = (d(1:2:end,:) + d(2:2:end,:))/sqrt(2); HH = (d(1:2:end,:) - d(2:2:end,:))/sqrt(2);
        varargout = {LL, HL, LH, HH};
    case 'inverse'
        [LL, HL, LH, HH] = varargin{:};
        a = zeros(2*size(LL,1), size(LL,2)); d = a;
        a(1:2:end,:) = (LL + LH)/sqrt(2); a(2:2:end,:) = (LL - LH)/sqrt(2);
        d(1:2:end,:) = (HL + HH)/sqrt(2); d(2:2:end,:) = (HL - HH)/sqrt(2);
        X = zeros(size(a,1), 2*size(a,2));
        X(:,1:2:end) = (a + d)/sqrt(2); X(:,2:2:end) = (a - d)/sqrt(2);
        varargout = {X};
    otherwise
        error('haar_dwt2:action', 'Unknown action.');
end
end
