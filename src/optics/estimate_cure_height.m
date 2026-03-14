function h_cured = estimate_cure_height(z, profile, threshold)
    % ESTIMATE_CURE_HEIGHT  Find the depth where a profile crosses a threshold.
    %
    %   Calculates the depth at which a monotonically-decreasing property
    %   profile drops below a critical threshold using linear interpolation.
    %   The returned depth represents the maximum solidification depth, with
    %   all shallower points also exceeding the threshold.
    %
    %   Args:
    %       z         : Depth vector (cm), must be monotonically increasing
    %       profile   : Property values at each depth (e.g., conversion, energy)
    %       threshold : Critical value separating solid from liquid
    %
    %   Returns:
    %       h_cured : Interpolated depth (cm) where profile == threshold.
    %                 Returns 0 if profile never reaches threshold.
    %                 Returns max(z) if profile exceeds threshold everywhere.
    %
    %   Example:
    %       z = linspace(0, 2, 500);
    %       profile = exp(-2.5 * z);  % decaying profile
    %       h = estimate_cure_height(z, profile, 0.1);

    % Edge case: profile never reaches threshold
    if all(profile < threshold)
        h_cured = 0;
        return;
    end

    % Edge case: profile exceeds threshold everywhere
    if all(profile >= threshold)
        h_cured = max(z);
        return;
    end

    % Find the last index where profile >= threshold
    idx = find(profile >= threshold, 1, 'last');

    z_a   = z(idx);
    val_a = profile(idx);

    z_b   = z(idx + 1);
    val_b = profile(idx + 1);

    % Linear interpolation to find z where profile == threshold
    fraction = (threshold - val_a) / (val_b - val_a);
    h_cured  = z_a + fraction * (z_b - z_a);
end
