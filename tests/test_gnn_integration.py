import torch

from src.enzyme_unified.gnn_encoder import TAGConvGNNEncoder
from src.enzyme_unified.mol_graph_utils import collate_mol_graphs, pad_atom_embeddings, smiles_to_graph
from src.enzyme_unified.substrate_multiview import SubstrateMultiViewFuser


def test_smiles_to_graph():
    smiles_list = ["CCO", "c1ccccc1", "CC(=O)O", "InvalidSMILES"]
    for smi in smiles_list:
        graph = smiles_to_graph(smi)
        assert graph.x.shape[1] == 37


def test_gnn_encoder():
    gnn = TAGConvGNNEncoder(d_atom=37, d_hidden=64, d_output=64, n_layers=2, k_hops=2)
    smiles_list = ["CCO", "c1ccccc1", "CC(=O)O", "CC(C)CC"]
    batch = collate_mol_graphs([smiles_to_graph(s) for s in smiles_list])
    atom_embeds, graph_embed = gnn(batch.x, batch.edge_index, batch.batch)
    assert graph_embed.shape == (len(smiles_list), 64)
    assert atom_embeds.shape[1] == 64


def test_pad_atom_embeddings():
    gnn = TAGConvGNNEncoder(d_atom=37, d_hidden=32, d_output=32, n_layers=2, k_hops=2)
    batch = collate_mol_graphs([smiles_to_graph("CCO"), smiles_to_graph("c1ccccc1")])
    atom_embeds, _ = gnn(batch.x, batch.edge_index, batch.batch)
    padded, mask = pad_atom_embeddings(atom_embeds, batch.batch, max_atoms=10)
    assert padded.shape == (2, 10, 32)
    assert mask.shape == (2, 10)


def test_multiview_fuser():
    fuser = SubstrateMultiViewFuser(d_molt5=768, d_gnn=64, d_proj=768)
    batch_size, token_len, atom_len = 2, 20, 10
    mol_tokens = torch.randn(batch_size, token_len, 768)
    mol_mask = torch.ones(batch_size, token_len, dtype=torch.bool)
    atom_tokens = torch.randn(batch_size, atom_len, 64)
    atom_mask = torch.ones(batch_size, atom_len, dtype=torch.bool)
    fused_tokens, fused_mask = fuser(mol_tokens, mol_mask, atom_tokens, atom_mask)
    assert fused_tokens.shape == (batch_size, token_len + atom_len, 768)
    assert fused_mask.shape == (batch_size, token_len + atom_len)
