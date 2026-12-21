classdef EventLibrary < handle
    % EventLibrary   Maintain a list of events.
    %
    % The class is used by the Sequence class to store events of an MRI
    % sequence defined using the Pulseq file format.
    %   See http://pulseq.github.io/
    %
    % This class is designed for *performance* so some functions can be
    % compiled to mex files using MATLAB's code generation. A parallel list
    % of IDs, data, and meta information is maintained to maximise search
    % speed.
    %
    % Sequence Properties:
    %    keys - A list of event IDs
    %    data - A struct array with field 'array' to store data of varying
    %           lengths, remaining compatible with codegen.
    %    lengths - Corresponding lengths of the data arrays
    %    type - Type to distinguish events in the same class (e.g.
    %           trapezoids and arbitrary gradients)
    %
    % Sequence Methods:
    %    find - Find an event in the library
    %    insert - Add a new event to the library
    %
    % See also   mr.Sequence
    %
    % Kelvin Layton <kelvin.layton@uniklinik-freiburg.de>
    % Stefan Kroboth <stefan.kroboth@uniklinik-freiburg.de>
    % Maxim Zaitsev <maxim.zaitsev@uniklinik-freiburg.de>

    properties
        keys;
        data;
        lengths;
        type;
        keymap;
        lookup_key;
        next_free_id;
        %id_hit_count;
    end

    methods
        function obj = EventLibrary()
            obj.keys = zeros(1,0);
            obj.data = struct('array',{});
            obj.lengths = zeros(1,0);
            obj.type = char(zeros(1,0));
            try
                obj.keymap = configureDictionary("string","double"); % dictionary("",[]); % use newer Matlab dictionary class if it is available -- this makes Pulseq ~40% faster
                obj.lookup_key = @(key,fallback) obj.keymap.lookup(key,'FallbackValue',fallback);
            catch
                %obj.keymap = containers.Map('KeyType', 'char', 'ValueType', 'double'); % fallback to containers.Map %,'UniformValues',true
                %if mr.aux.isOctave
                %    obj.lookup_key = @(key,fallback) mr.aux.containers_map_lookup_ik(obj.keymap,key,fallback);
                %else
                %    obj.lookup_key = @(key,fallback) mr.aux.containers_map_lookup_ex(obj.keymap,key,fallback);
                %end
                if mr.aux.isOctave
                  obj.keymap = mr.aux.BalancedBST(256);
                  obj.lookup_key = @(key,fallback) obj.keymap.lookup(key,fallback);
                else
                  obj.keymap = containers.Map('KeyType', 'char', 'ValueType', 'double'); % fallback to containers.Map %,'UniformValues',true
                  obj.lookup_key = @(key,fallback) mr.aux.containers_map_lookup_ex(obj.keymap,key,fallback);
                end
            end
            obj.next_free_id = 1;
            %obj.id_hit_count=[];
        end

        function [id, found] = find(obj, data, type)
            %find Lookup a data structure in the given library.
            %   [id,found]=find(lib,data) Return the index of the data in
            %   the library. If the data does not exist in the library then
            %   the index for the next new entry is returned.
            %
            %   The data is a 1xN array with event-specific data.
            %
            %   See also  insert mr.Sequence.addBlock

            % use map index for faster searches
            % matlab is extremely limited with regard to advanced containers
            % we therefore are forced to use hashed map and convert data to a
            % string
            if nargin < 3
                type = '';
            end
            data_string = sprintf('%.6g ', data); % precision can be discussed
            if ~isempty(type) && type(1) ~= char(0)
                data_string = [data_string type];
            else
                data_string = data_string(1:end-1);
            end
            % try-catch code further below performs ~20% faster for MPRAGE and just a bit slower for TSE
            % if obj.keymap.isKey(data_string)
            %     id = obj.keymap(data_string);
            %     found = true;
            % else
            %     id = obj.next_free_id;
            %     found = false;
            % end
            % containers.Map does not have a proper find/lookup function so we use direct
            % access and catch the possible error
            id = obj.lookup_key(data_string,0);
            found = (id~=0);
            if ~found
                id = obj.next_free_id;
            end
        end

        function [id, found] = find_or_insert(obj, data, type)
            %find Lookup a data structure in the given library.
            %   [id,found]=find_or_insert(lib,data) Return the index of the data in
            %   the library. If the data does not exist in the library it
            %   is inserted right away
            %
            %   The data is a 1xN array with event-specific data.
            %
            %   See also  insert mr.Sequence.addBlock

            % use map index for faster searches
            % matlab is extremely limited with regard to advanced contasiners
            % we therefore are forced to use hashed map and convert data to a
            % string
            if nargin < 3
                type = '';
            end
            data_string = sprintf('%.6g ', data); % precision can be discussed
            if ~isempty(type) && type(1) ~= char(0)
                data_string = [data_string type];
            else
                data_string = data_string(1:end-1);
            end
            % try-catch code further below performs ~20% faster for MPRAGE and just a bit slower for TSE
            % if obj.keymap.isKey(data_string)
            %     id = obj.keymap(data_string);
            %     found = true;
            %     %obj.id_hit_count(id)=obj.id_hit_count(id)+1;
            % else
            %     id = obj.next_free_id;
            %     found = false;
            %     % insert
            %     obj.keys(id) = id;
            %     obj.data(id).array = data;
            %     obj.lengths(id) = length(data);
            %     if nargin>2
            %         obj.type(id) = type;
            %     end
            %     obj.keymap(data_string) = id;
            %     %obj.id_hit_count(id)=0;
            %     obj.next_free_id=id+1; % update next_free_id
            % end
            % containers.Map does not have a proper find function so we use direct
            % access and catch the possible error
            id = obj.lookup_key(data_string,0);
            found = (id~=0);
            if ~found
                id = obj.next_free_id;
                % insert
                obj.keys(id) = id;
                obj.data(id).array = data;
                obj.lengths(id) = length(data);
                if nargin>2
                    obj.type(id) = type;
                end
                obj.keymap(data_string) = id;
                %obj.id_hit_count(id)=0;
                obj.next_free_id=id+1; % update next_free_id
            end
        end

        function id=insert(obj, id, data, type)
            %insert Add event to library
            %
            % See also find

            if id==0 % get the next free ID
                id = obj.next_free_id;
            end

            obj.keys(id) = id;
            obj.data(id).array = data;
            obj.lengths(id) = length(data);
            if nargin>3
                obj.type(id) = type;
            else
                type = '';
            end

            % use map index for faster searches
            % matlab is extremely limited with regard to advanced containers
            % we therefore are forced to use hashed map and convert data to a
            % string
            data_string = sprintf('%.6g ', data); % precision can be discussed
            if ~isempty(type) && type(1) ~= char(0)
                data_string = [data_string type];
            else
                data_string = data_string(1:end-1);
            end
            obj.keymap(data_string) = id;
            %obj.id_hit_count(id)=0;
            if id>=obj.next_free_id
                obj.next_free_id=id+1; % update next_free_id
            end
        end

        function update(obj, id, old_data, new_data, type)
            if length(obj.keys)>=id
                old_type = '';
                if length(obj.type)>=id
                    old_type = obj.type(id);
                end
                data_string = sprintf('%.6g ', old_data); % see EventLibrary.insert()
                if ~isempty(old_type) && old_type(1) ~= char(0)
                    data_string = [data_string old_type]; % MZ: I'm not really convinced we need this old_type here
                else
                    data_string = data_string(1:end-1);
                end
                % % this code eliminates the warning but is twice as slow as
                % % a simple 'remove'
                % if obj.keymap.isKey(data_string)
                %     obj.keymap_remove(data_string);
                % else
                %     % see if the data have been updated already
                %     data_string_new=sprintf('%.6g ', new_data); % see EventLibrary.insert()
                %     if ~isempty(old_type) && old_type(1) ~= char(0)
                %         data_string_new=[data_string_new old_type];
                %     else
                %         data_string_new=data_string_new(1:end-1);
                %     end
                %     if ~obj.keymap.isKey(data_string_new)
                %         warning('The old key (old_data) could not be found and the new key (new_data) does not exist either, looks like there is some inconsistency going');
                %     end
                % end
                obj.keymap_remove(data_string);
            end
            if nargin>4
                insert(obj, id, new_data, type);
            else
                insert(obj, id, new_data);
            end
        end

        function update_data(obj, id, old_data, new_data, type)
            %[id, found] = find(obj, old_data);
            %if found
                if nargin>4
                    update(obj, id, old_data, new_data, type);
                else
                    update(obj, id, old_data, new_data)
                end
            %else
            %    if nargin>3
            %        insert(obj, id, new_data, type);
            %    else
            %        insert(obj, id, new_data)
            %    end
            %end
        end

        function out = get(obj, id)
            %get Get element from library by key
            %
            % See also find
            out = struct;
            out.key = obj.keys(id);
            out.data = obj.data(id).array;
            out.length = obj.lengths(id);
            out.type = obj.type(id);
        end

        function keymap_remove(obj, key)
            %keymap_remove Remove a key from either keymap implementation
            if isa(obj.keymap, 'dictionary')
                obj.keymap = obj.keymap.remove(key);
            else
                obj.keymap.remove(key);
            end
        end

        function set_type(obj, id, type)
            %set_type Set the type of an existing event and update its lookup key
            if length(obj.keys)<id || obj.keys(id)~=id
                error('Event ID %d not found in library', id);
            end

            if length(obj.type)>=id
                old_type = obj.type(id);
            else
                old_type = '';
            end
            old_key = sprintf('%.6g ', obj.data(id).array);
            if ~isempty(old_type) && old_type(1) ~= char(0)
                old_key = [old_key old_type];
            else
                old_key = old_key(1:end-1);
            end
            if obj.lookup_key(old_key,0)==id
                obj.keymap_remove(old_key);
            end

            obj.type(id) = type;
            new_key = sprintf('%.6g ', obj.data(id).array);
            if ~isempty(type) && type(1) ~= char(0)
                new_key = [new_key type];
            else
                new_key = new_key(1:end-1);
            end
            obj.keymap(new_key) = id;
        end

    end

end

