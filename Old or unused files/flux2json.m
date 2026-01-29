function flux2json(model, solution, outputFolder)

rxns = model.rxns;
rxnNames = model.rxnNames;
flux = solution;

T = table(rxns,rxnNames,flux);




% Extract the key-value pairs from the data
keys = table2array(T(:,1));
values = table2array(T(:,3));

% Convert the key-value pairs to a struct
jsonStruct = struct;
for i = 1:numel(keys)
    key = keys{i};
    value = values(i);
    try
        jsonStruct.(key) = value;
    catch
        if contains(key,'[')
            key = regexprep(key,'[\w\*]','');
        elseif contains(key,'-')
            key = regexprep(key,'-','');

        else
            key = ['x_',key];
            jsonStruct.(key) = value;
        end

    end
end
% Convert the struct to JSON format
jsonString = jsonencode(jsonStruct);

% Write the JSON string to a file
fid = fopen([outputFolder filesep 'data.json'], 'w');
if fid == -1
    error('Could not open file for writing');
end
fwrite(fid, jsonString, 'char');
fclose(fid);



end