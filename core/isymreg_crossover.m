function [son,daughter] = isymreg_crossover(mum,dad,isr)

m_position = isymreg_pick_node(mum,0,isr);
d_position = isymreg_pick_node(dad,0,isr);

[m_main,m_sub] = isymreg_extract_subtree(m_position,mum);
[d_main,d_sub] = isymreg_extract_subtree(d_position,dad);

daughter = strrep(m_main,'$',d_sub);
son = strrep(d_main,'$',m_sub);