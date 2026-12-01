% Пример: линия из MATLAB → SynchrotronSim → результаты в MATLAB.
% Сервер (в корне проекта SynchrotronSim):  py -3.14 ss_server.py sim --port 8703
% В MATLAB: addpath('<проект>/matlab'); example_line

ss = SynchrotronSim('http://127.0.0.1:8703');
disp(ss.ping());

lte = sprintf(['D05: DRIF, L=0.5\n' ...
               'D10: DRIF, L=1.0\n' ...
               'QF: KQUAD, L=0.2, K1=2.5\n' ...
               'QD: KQUAD, L=0.2, K1=-2.5\n' ...
               'BPM: MONI\n' ...
               'LN: LINE=(D05, QF, D10, QD, D10, BPM, D05)\n']);
m = ss.open('lte', lte, 'energy_mev', 3000, 'line', true, 'nsl', 40, ...
            'twiss0', struct('beta_x', 3.0, 'alpha_x', -0.4, 'beta_y', 2.0, 'alpha_y', 0.3));
fprintf('линия: %d элементов, длина %.3f м\n', m.n_elements, m.length);

R = ss.matrix(m.session);                  % матрица линии 6×6 (x px y py t delta)
disp(R.R(1:4, 1:4));

P = [1e-3 0 0 0 0 0; 0 0 1e-3 0 0 0];     % две частицы (строки)
out = ss.track(m.session, P, 1);           % на финише
E = ss.track(m.session, P, 1, 'mode', 'elements');   % на выходе каждого элемента: N×(n+1)×6
disp(out);

ss.set(m.session, containers.Map({'element.QF.k1'}, {2.8}));   % воздействие: градиент QF
tw = ss.twiss(m.session);
plot(tw.s, tw.betax, '-o', tw.s, tw.betay, '-s'); grid on
xlabel('s, м'); ylabel('\beta, м'); legend('\beta_x', '\beta_y');

ss.close(m.session);
