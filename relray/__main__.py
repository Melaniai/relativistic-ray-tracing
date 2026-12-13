import argparse
import json
from .physical import physical_scales
from .experiments import run
from .render import render


def main():
    p=argparse.ArgumentParser(description='Relativistic null-geodesic experiments')
    sub=p.add_subparsers(dest='command',required=True)
    e=sub.add_parser('experiments'); e.add_argument('--output',default='results')
    r=sub.add_parser('render'); r.add_argument('--spin',type=float,default=0.9)
    r.add_argument('--inclination',type=float,default=75.); r.add_argument('--resolution',type=int,default=500)
    r.add_argument('--extent',type=float,default=23.); r.add_argument('--step',type=float,default=.012)
    r.add_argument('--outer',type=float,default=25.); r.add_argument('--output',default='results/kerr')
    q=sub.add_parser('scales'); q.add_argument('--mass',type=float,required=True); q.add_argument('--spin',type=float,default=0.); q.add_argument('--radius',type=float,default=10.)
    args=p.parse_args()
    if args.command=='experiments':
        run(args.output)
    elif args.command=='scales':
        print(json.dumps(physical_scales(args.mass,args.spin,args.radius),indent=2))
    else:
        if args.resolution<16 or args.extent<=0:
            p.error('Resolution must be >=16 and extent positive')
        render(args.output,a=args.spin,inclination=args.inclination,resolution=args.resolution,extent=args.extent,step=args.step,outer=args.outer)


if __name__=='__main__':
    main()
