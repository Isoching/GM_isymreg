classdef isymreg_model_filter

    properties (SetAccess = public)
        minR2train = 0;
        maxComplexity = Inf;
        paretoFront = false;
        maxVars = Inf;
        minVars = 0;
        includeVars =[];
        excludeVars = [];
        removeDuplicates = true;
    end

    methods

        function obj = set.removeDuplicates(obj, bool)
            if ~islogical(bool)
                disp('Error: removeDuplicates must either be set to true or false');
                return;
            end
            obj.removeDuplicates=bool;
        end

        function obj = set.excludeVars(obj,varList)

            if isempty(varList)
                obj.excludeVars = varList;
                return;
            end

            if size(varList,1) > 1
                disp('Error: supplied list must be a row vector of input variable numbers.');
                return;
            end

            if any(find(varList <= 0))
                disp('Error: 0 or negative numbers are not valid input variable numbers.');
                return;
            end

            if numel(varList) ~= numel(unique(varList))
                disp('Error: supplied list must not contain duplicate input variable numbers.');
                return;
            end

            if ~isempty(intersect(varList,obj.includeVars))
                disp('Error: supplied exclude list contains variables on the include list.');
                return;
            end

            obj.excludeVars = varList;

        end

        function obj = set.includeVars(obj,varList)

            if isempty(varList)
                obj.includeVars = varList;
                return;
            end

            if size(varList,1) > 1
                disp('Error: supplied list must be a row vector of input variable numbers.');
                return;
            end

            if any(find(varList <= 0))
                disp('Error: 0 or negative numbers are not valid input variable numbers.');
                return;
            end

            if numel(varList) ~= numel(unique(varList))
                disp('Error: supplied list must not contain duplicate input variable numbers.');
                return;
            end

            if numel(varList) > obj.maxVars
                disp('Error: supplied list must not exceed the maxVars filter property.');
                return;
            end

            if ~isempty(intersect(varList,obj.excludeVars))
                disp('Error: supplied include list contains variables on the exclude list.');
                return;
            end

            obj.includeVars = varList;

        end

        function obj = set.minR2train(obj,r2min)

            if ~isa(r2min,'double')
                disp('Error: minimum R^2 training must be between 0 and 1.');
                return;
            end

            if r2min < 0 || r2min > 1
                disp('Error: minimum R^2 training must be between 0 and 1.');
                return;
            end
            obj.minR2train = r2min;
        end

        function obj = set.maxVars(obj,maxvars)

            if ~isa(maxvars,'double')
                disp('Error: max. input vars must be greater than 0.');
                return;
            end

            if maxvars < 1
                disp('Error: max. input vars must be greater than 0.');
                return;
            end

            if maxvars < obj.minVars
                disp('Error: max. input vars must be equal to or greater than min. input vars.');
                return;
            end

            obj.maxVars = maxvars;
        end

        function obj = set.minVars(obj,minvars)

            if ~isa(minvars,'double')
                disp('Error: min. input vars must be 1 or greater');
                return;
            end

            if minvars < 1
                disp('Error: min. input vars must be 1 or greater');
                return;
            end

            if minvars > obj.maxVars
                disp('Error: min. input vars must be smaller than or equal to max. input vars.');
                return;
            end

            obj.minVars = minvars;
        end

        function obj = set.maxComplexity(obj,maxc)

            if ~isa(maxc,'double')
                disp('Error: maximum complexity must be a number greater than 1.');
                return;
            end

            if maxc < 1
                disp('Error: maximum complexity must be a number greater than 1.');
                return;
            end
            obj.maxComplexity = maxc;
        end

        function obj = set.paretoFront(obj,bool)

            if ~islogical(bool)
                disp('Error: paretoFront must either be set to true or false');
                return;
            end
            obj.paretoFront = bool;
        end

        function [isr,filterInds] = applyFilter(obj,isr)

            if nargin < 2
                error('Usage is APPLYFILTER(ISYMREG)');
            end

            if ~isfield(isr.fitness,'r2train')
                error('isymreg_model_filter requires R^2 training data from a multigene regression population.');
            end

            if isr.runcontrol.pop_size > 1000
                disp('Please wait, this may take a few moments...');
            end

            filterInds = (isr.fitness.r2train >= obj.minR2train) & (isr.fitness.complexity <= obj.maxComplexity);
            locations = find(filterInds);
            numLeft = numel(locations);
            disp([num2str(numLeft) ' models passed R^2 training (>= ' num2str(obj.minR2train) ') and expressional complexity (<= ' int2str(obj.maxComplexity)  ') filter ...']);

            if numLeft == 0
               isr = [];
               return;
            end

            if obj.paretoFront
                disp('Computing pareto front on training data...');
                paretoInds = isymreg_pareto_rank_one([(1-isr.fitness.r2train) isr.fitness.complexity]);
                filterInds = filterInds & paretoInds;
            end

            if ~isinf(obj.maxVars) || obj.minVars || ~isempty(obj.includeVars) || ~isempty(obj.excludeVars)

                locations = find(filterInds);
                numLeft = numel(locations);
                disp(['Applying variable filter to ' num2str(numLeft) ' remaining models ...']);

                for i=1:numLeft
                    hvec = isymreg_model_input_frequency(isr,locations(i));
                    vars = find(hvec);
                    numvars = numel(vars);

                    if numvars > obj.maxVars || numvars < obj.minVars
                        filterInds(locations(i)) = false;
                    else

                        if ~isempty(obj.excludeVars)
                            if ~isempty(intersect(vars,obj.excludeVars))
                                filterInds(locations(i)) = false;
                            end
                        end

                        if ~isempty(obj.includeVars)
                            intersection = intersect(vars,obj.includeVars);
                            if  numel(intersection) < numel(obj.includeVars)
                                filterInds(locations(i)) = false;
                            end
                        end

                    end

                end
            end

            if obj.removeDuplicates && ~isr.info.duplicatesRemoved

                locations = find(filterInds);
                numLeft = numel(locations);
                disp(['Removing genotype duplicates from ' num2str(numLeft) ' remaining models ...']);

                for i=1:numLeft

                    for j=1:numLeft

                        if i~=j && locations(i) && locations(j)
                            model_i = isr.pop{locations(i)};
                            model_j = isr.pop{locations(j)};

                            if numel(model_i) ~= numel(model_j)
                                continue
                            end

                            if isequal(sort(model_i),sort(model_j))
                                filterInds(locations(j)) = false;
                                locations(j)=0;
                            end
                        end

                    end

                end

                isr.info.duplicatesRemoved = true;
            end

            numModels = sum(filterInds);

            if numModels == 0
                disp('No models matching all filter criteria were found.');
                isr=[];
                return
            end

            isr.pop = isr.pop(filterInds);
            isr.fitness.returnvalues = isr.fitness.returnvalues(filterInds);
            isr.fitness.values = isr.fitness.values(filterInds);
            isr.fitness.r2train = isr.fitness.r2train(filterInds);

            if isfield(isr.fitness,'r2val')
                isr.fitness.r2val = isr.fitness.r2val(filterInds);
            end

            if isfield(isr.fitness,'r2test')
                isr.fitness.r2test = isr.fitness.r2test(filterInds);
            end

            isr.fitness.complexity = isr.fitness.complexity(filterInds);
            isr.fitness.nodecount = isr.fitness.nodecount(filterInds);
            isr.runcontrol.pop_size = numModels;
            isr.info.filtered = true;
            isr.info.lastFilter = obj;
            isr.source = 'isymreg_model_filter';
            disp([num2str(numModels) ' models passed the filtering process.']);
        end

    end

end
