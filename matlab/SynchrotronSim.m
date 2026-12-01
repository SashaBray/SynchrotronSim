classdef SynchrotronSim < handle
    % Клиент JSON-API симулятора SynchrotronSim (synchrotronsim.jsonapi). Машину и управляющие воздействия
    % готовит MATLAB, считает SynchrotronSim (сервер: py -3.14 ss_server.py sim), результаты приходят
    % массивами MATLAB. Логика контуров здесь не воспроизводится — задаются уже готовые воздействия.
    %
    %   ss = SynchrotronSim('http://127.0.0.1:8703');                       % сервер на этом компьютере
    %   ss = SynchrotronSim('http://calc-pc:8703', strtrim(fileread('lab.token')));   % в сети — с токеном
    %   m  = ss.open('lte', fileread('line.lte'), 'energy_mev', 3000, 'line', true, 'nsl', 40, ...
    %                'twiss0', struct('beta_x', 3, 'alpha_x', -0.4, 'beta_y', 2, 'alpha_y', 0.3));
    %   ss.set(m.session, containers.Map({'element.QF.k1'}, {2.8}));    % воздействие (адрес ручки → значение)
    %   P  = [1e-3 0 0 0 0 0; 0 0 1e-3 0 0 0];                          % частицы: x px y py t delta (строки)
    %   out = ss.track(m.session, P, 100);                              % N×6 после 100 оборотов/проходов
    %   tw  = ss.twiss(m.session);  plot(tw.s, tw.betax)                 % функции Твисса
    %   R   = ss.matrix(m.session);                                     % матрица 6×6 оборота/линии
    %   ss.close(m.session);
    %
    % Источник машины в open — ровно один: 'lattice_id' (решётка хранилища), 'lte' (текст .lte),
    % 'elements' (массив структур: type, name, L, k1, angle, …). Режимы track: 'final' | 'turns' | 'elements' |
    % 'bpm' | 'loss'. Массивы приходят в порядке индексов как в Python (N×6, N×T×6 …).
    properties
        Url                 % http://хост:порт
        Token = ''          % токен площадки (в сети обязателен)
        Timeout = 600       % с
        Arrays = 'b64'      % 'b64' — быстрые массивы (base64), 'list' — вложенные списки JSON
    end

    methods
        function obj = SynchrotronSim(url, token)
            if nargin < 1 || isempty(url), url = 'http://127.0.0.1:8703'; end
            obj.Url = regexprep(char(url), '/+$', '');
            if nargin >= 2 && ~isempty(token), obj.Token = strtrim(char(token)); end
        end

        function info = ping(obj)
            info = webread([obj.Url '/v1/ping'], obj.options());
        end

        function r = call(obj, op, varargin)
            % Общий вызов: r = ss.call('track', 'session', 1, 'particles', P, 'turns', 10)
            req = struct('op', op, 'arrays', obj.Arrays);
            for i = 1:2:numel(varargin)
                req.(varargin{i}) = varargin{i + 1};
            end
            txt = webwrite([obj.Url '/v1/call'], jsonencode(req), obj.options());
            out = jsondecode(txt);
            if ~out.ok
                error('SynchrotronSim:api', '%s: %s', out.error, out.message);
            end
            r = SynchrotronSim.decode(out.result);
        end

        function m = open(obj, varargin)
            m = obj.call('open', varargin{:});
        end

        function v = set(obj, session, values)
            % values — containers.Map: адрес ручки → число или вектор (поля структуры не могут содержать точки)
            v = obj.call('set', 'session', session, 'values', values);
        end

        function v = get(obj, session, knobs)
            v = obj.call('get', 'session', session, 'knobs', cellstr(knobs));
        end

        function reset(obj, session)
            obj.call('reset', 'session', session);
        end

        function out = track(obj, session, particles, turns, varargin)
            % varargin: 'mode', 'final'|'turns'|'elements'|'bpm'|'loss', 'turn0', k, 'limit', м, 'rows', [...]
            if nargin < 4 || isempty(turns), turns = 1; end
            out = obj.call('track', 'session', session, 'particles', double(particles), 'turns', turns, ...
                           varargin{:});
        end

        function v = observe(obj, session, observables)
            v = obj.call('observe', 'session', session, 'observables', cellstr(observables));
        end

        function tw = twiss(obj, session)
            tw = obj.call('twiss', 'session', session);
        end

        function R = matrix(obj, session, elements)
            if nargin < 3, elements = false; end
            R = obj.call('matrix', 'session', session, 'elements', logical(elements));
        end

        function R = response(obj, session, knobs, observables)
            R = obj.call('response', 'session', session, 'knobs', cellstr(knobs), ...
                         'observables', cellstr(observables));
        end

        function close(obj, session)
            obj.call('close', 'session', session);
        end
    end

    methods (Access = private)
        function o = options(obj)
            if isempty(obj.Token)
                o = weboptions('MediaType', 'application/json', 'ContentType', 'text', 'Timeout', obj.Timeout);
            else
                o = weboptions('MediaType', 'application/json', 'ContentType', 'text', 'Timeout', obj.Timeout, ...
                               'HeaderFields', {'Authorization', ['Bearer ' obj.Token]});
            end
        end
    end

    methods (Static)
        function v = decode(x)
            % Метки synchrotronsim.jsonwire после jsondecode ($nd → x_nd и т. п.) → массивы MATLAB.
            if isstruct(x)
                f = fieldnames(x);
                if isscalar(x) && numel(f) == 1
                    switch f{1}
                        case 'x_nd', v = SynchrotronSim.ndarray(x.x_nd); return
                        case 'x_t',  v = SynchrotronSim.decode(x.x_t); return
                        case 'x_f',  v = str2double(x.x_f); return
                        case 'x_b',  v = matlab.net.base64decode(x.x_b); return
                    end
                end
                v = x;
                for k = 1:numel(x)
                    for i = 1:numel(f)
                        v(k).(f{i}) = SynchrotronSim.decode(x(k).(f{i}));
                    end
                end
            elseif iscell(x)
                v = cellfun(@SynchrotronSim.decode, x, 'UniformOutput', false);
            else
                v = x;
            end
        end

        function v = ndarray(c)
            % {dtype, форма, base64} — массив numpy в C-порядке → массив MATLAB с тем же порядком индексов.
            dt = c{1}; shp = double(c{2}(:)'); raw = uint8(matlab.net.base64decode(c{3}));
            switch dt(2:end)
                case 'f8', v = typecast(raw, 'double');
                case 'f4', v = typecast(raw, 'single');
                case 'i8', v = typecast(raw, 'int64');
                case 'i4', v = typecast(raw, 'int32');
                case 'u1', v = raw;
                case 'b1', v = logical(raw);
                otherwise, error('SynchrotronSim:dtype', 'тип массива %s не поддержан', dt);
            end
            if isempty(shp)
                v = v(1);
            elseif numel(shp) == 1
                v = v(:);
            else
                v = permute(reshape(v, fliplr(shp)), numel(shp):-1:1);
            end
        end
    end
end
