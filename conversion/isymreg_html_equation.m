function strOut = isymreg_html_equation(isr,eqn,numDigits)

strOut = [];

if nargin < 2
    disp('Usage is HTMLEQUATION(EQN,ISYMREG)');
    return;
end

if ~isr.info.toolbox.symbolic()
    error('The Symbolic Math Toolbox is required to use this function.');
end

if nargin < 3 || isempty(numDigits)
    numDigits = 4;
end

if numDigits < 2
    error('The number of digits must be > 1.');
end

modelform = true;

if isa(eqn,'sym')
    modelform = false;
elseif isnumeric(eqn)
    model = isymreg_model_to_struct(isr,eqn,false,true,false);
elseif strcmpi(eqn,'best')
    model = isymreg_model_to_struct(isr,'best',false,true,false);
elseif strcmpi(eqn,'selected')
    model = isymreg_model_to_struct(isr,'selected',false,true,false);
elseif strcmpi(eqn,'testbest')
    model = isymreg_model_to_struct(isr,'testbest',false,true,false);
elseif strcmpi(eqn,'valbest')
    model = isymreg_model_to_struct(isr,'valbest',false,true,false);
else
    modelform = false;
end

if modelform

    if model.valid
        eqn = formattedPrecisChar(model.sym,numDigits);
    else
        disp(['Invalid model specified. Reason: ' model.invalidReason]);
        return;
    end

else
    eqn = formattedPrecisChar(eqn,numDigits);
end

pat1 = 'x(\d+)';
pat2='\^([-]?\d+(\.\d*)?|\.\d+)';
pat3 = '\^((\()[-]?\d+(/)\d+(\)))';

strOut = regexprep(eqn,pat1,'x<sub>$1</sub>');
strOut = regexprep(strOut,pat2,'<sup>$1</sup>');

strOut = strrep(strOut,'^(1/2)','<sup>1/2</sup>');
strOut = strrep(strOut,'^(3/2)','<sup>3/2</sup>');
strOut = strrep(strOut,'^(1/4)','<sup>1/4</sup>');
strOut = strrep(strOut,'^(1/8)','<sup>1/8</sup>');

strOut = regexprep(strOut,pat3,'<sup>$1</sup>');

strOut = strrep(strOut,'*',' ');

for i = 1:numel(isr.nodes.inputs.names)
    if ~isempty(isr.nodes.inputs.names{i})
        strOut = strrep(strOut,isr.nodes.inputs.namesPlain{i},isr.nodes.inputs.names{i});
    end
end

function eqn = formattedPrecisChar(symEq,numDigits)

if ~isa(symEq,'sym')
    eqn = symEq;
    return;
end

verReallyOld = verLessThan('matlab', '7.7.0');

if nargin < 2 || isempty(numDigits)
    numDigits = 4;
end

userDigits = char(feval(symengine,'Pref::outputDigits'));

if ~verReallyOld
    evalin(symengine,['Pref::outputDigits(' int2str(numDigits) ')']);
end

eqn = char(vpa(symEq,numDigits));

if ~verReallyOld
    evalin(symengine,['Pref::outputDigits(' userDigits ')']);
end
