function output = isymreg_html_format(input)

output = strrep(input,'</sub>','</span>');
output = strrep(output,'</sup>','</span>');
output = strrep(output,'<sub>','<span style="position:relative;top: 0.3em;font-size:0.7em">');
output = strrep(output,'<sup>','<span style="position:relative;bottom: 0.3em;font-size:0.7em">');
