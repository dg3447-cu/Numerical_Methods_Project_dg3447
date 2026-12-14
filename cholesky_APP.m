% Interactive Cholesky calculator.
% GUI design is by Claude.

function cholesky_app
    % ------- Build the window -------
    fig = uifigure('Name', 'Cholesky Calculator', 'Position', [100 100 600 540]);
    g = uigridlayout(fig, [8 2]);
    g.RowHeight = {30, 30, 22, 110, 35, 50, 22, '1x'};
    g.ColumnWidth = {'1x', '1x'};

    title_label = uilabel(g, 'Text', 'Cholesky Factorization Calculator', ...
        'FontSize', 18, 'FontWeight', 'bold');
    title_label.Layout.Row = 1; title_label.Layout.Column = [1 2];

    size_label = uilabel(g, 'Text', 'Matrix size:', 'HorizontalAlignment', 'right');
    size_label.Layout.Row = 2; size_label.Layout.Column = 1;
    size_dropdown = uidropdown(g, 'Items', {'2x2', '3x3'}, 'Value', '3x3', ...
        'ValueChangedFcn', @(~, ~) on_size_change());
    size_dropdown.Layout.Row = 2; size_dropdown.Layout.Column = 2;

    input_label = uilabel(g, 'Text', 'Matrix A (click a cell to edit):', 'FontWeight', 'bold');
    input_label.Layout.Row = 3; input_label.Layout.Column = [1 2];
    input_table = uitable(g);
    input_table.Layout.Row = 4; input_table.Layout.Column = [1 2];

    factor_button = uibutton(g, 'Text', 'Factor', 'FontWeight', 'bold', ...
        'ButtonPushedFcn', @(~, ~) on_factor());
    factor_button.Layout.Row = 5; factor_button.Layout.Column = [1 2];

    status_label = uilabel(g, 'Text', 'Enter a matrix and press Factor.', 'WordWrap', 'on');
    status_label.Layout.Row = 6; status_label.Layout.Column = [1 2];

    R_label = uilabel(g, 'Text', 'Cholesky factor R  (A = RᵀR)', 'FontWeight', 'bold');
    R_label.Layout.Row = 7; R_label.Layout.Column = 1;
    eig_label = uilabel(g, 'Text', 'Eigenvalues of A', 'FontWeight', 'bold');
    eig_label.Layout.Row = 7; eig_label.Layout.Column = 2;

    R_table = uitable(g);
    R_table.Layout.Row = 8; R_table.Layout.Column = 1;
    eig_table = uitable(g, 'ColumnName', {'λ'});
    eig_table.Layout.Row = 8; eig_table.Layout.Column = 2;

    bad_style = uistyle('BackgroundColor', [1 0.75 0.75], 'FontWeight', 'bold');
    on_size_change(); % fill in the default matrix

    % ------- Callbacks -------
    % Reset the input table when the matrix size changes
    function on_size_change()
        if strcmp(size_dropdown.Value, '2x2')
            A_default = [4 2; 2 3];
        else
            A_default = [4 2 0; 2 3 1; 0 1 2];
        end
        n = size(A_default, 1);
        names = arrayfun(@num2str, 1:n, 'UniformOutput', false);
        input_table.Data = A_default;
        input_table.ColumnName = names;
        input_table.RowName = names;
        input_table.ColumnEditable = true(1, n);
        clear_outputs();
        status_label.Text = 'Enter a matrix and press Factor.';
        status_label.FontColor = [0 0 0];
    end

    % Try the factorization and show the eigenvalues
    function on_factor()
        A = input_table.Data;
        clear_outputs();
        if any(isnan(A(:)))
            show_status('Every entry must be a number.', false);
            return
        end

        % Eigenvalues, flagging any that are not real and positive
        lambda = eig(A);
        tol = 10 * eps * max(1, norm(A));
        bad = abs(imag(lambda)) > tol | real(lambda) <= tol;
        eig_table.Data = arrayfun(@format_eig, lambda, 'UniformOutput', false);

        % Cholesky needs A = A'; my implementation only reads the upper
        % triangle, so a nonsymmetric A must be rejected up front
        if norm(A - A', 'fro') > tol
            highlight(bad);
            show_status(['Failed: A is not symmetric, so Cholesky does not apply. ' ...
                not_positive_text(bad)], false);
            return
        end

        [R, ok, failed_col] = custom_chol(A);
        if ok
            R_table.Data = R;
            n = size(A, 1);
            names = arrayfun(@num2str, 1:n, 'UniformOutput', false);
            R_table.ColumnName = names; R_table.RowName = names;
            show_status(sprintf(['Success: A is positive definite. ' ...
                'Residual ||RᵀR − A|| = %.2g'], norm(R' * R - A, 'fro')), true);
        else
            highlight(bad);
            show_status(sprintf(['Failed at column %d: the value under the square root ' ...
                'is not positive, so A is not positive definite. %s'], ...
                failed_col, not_positive_text(bad)), false);
        end
    end

    % ------- Display helpers -------
    function clear_outputs()
        R_table.Data = [];
        eig_table.Data = {};
        removeStyle(eig_table);
    end

    function highlight(bad)
        if any(bad)
            addStyle(eig_table, bad_style, 'row', find(bad));
        end
    end

    function show_status(text, success)
        status_label.Text = text;
        if success
            status_label.FontColor = [0 0.5 0];
        else
            status_label.FontColor = [0.8 0 0];
        end
    end
end

% Describe which eigenvalues failed the test
function text = not_positive_text(bad)
    if any(bad)
        text = 'Highlighted eigenvalues are not real and positive.';
    else
        text = 'All eigenvalues are real and positive.';
    end
end

% Show a real eigenvalue as a number and a complex one as a + bi
function s = format_eig(lambda)
    if imag(lambda) == 0
        s = sprintf('%.6g', lambda);
    else
        s = sprintf('%.6g %+.6gi', real(lambda), imag(lambda));
    end
end

% My implementation of Cholesky factorization, with one addition:
% it stops if the value under the square root is not positive,
% instead of returning a complex R.
function [R, ok, failed_col] = custom_chol(A)
    n = size(A, 1);
    R = zeros(n);
    ok = true; failed_col = 0;
    % Compute R manually
    for j = 1:n
        for i = 1:j - 1
            R(i, j) = (A(i, j) - R(1: i - 1, i)' * R(1:i - 1, j)) / R(i, i);
        end
        s = A(j, j) - R(1:j - 1, j)' * R(1:j - 1, j);
        if s <= 0
            ok = false; failed_col = j;
            return
        end
        R(j, j) = sqrt(s);
    end
end
